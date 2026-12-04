"""FASTQ input, decompression, parsing, and per-file read processing."""
import multiprocessing as mp
import os
import pickle
import tempfile
import zlib
from collections import deque
from contextlib import contextmanager
from gzip import BadGzipFile

import numpy as np
import psutil
from tqdm import tqdm
from isal import igzip, isal_zlib

from .matching import _component_read_length, binary_converter, find_guide
from .inputs import Features
from .errors import Fast2QError
from .reporting import colourful_errors, set_quiet
from .sequence import _READ_CODES, N_CODE, border_finder, seq2bin

SPLIT_BLOCK_BYTES = 8 * 1024 * 1024
SPLIT_READ_BYTES = 128 * 1024
SPLIT_MAX_WORKERS = 5
_split_worker = {}                       # per-process state of file-split workers

# Workers are always started as fresh processes ("spawn"), the only method on Windows and
# macOS, so Linux behaves the same (instead of fork / forkserver depending on the Python
# version) and never forks a process that has threads running.
WORKER_CONTEXT = mp.get_context("spawn")


@contextmanager
def _worker_pool(processes, initializer, initargs):
    """
    A WORKER_CONTEXT pool whose initializer reads `initargs` from a temporary file.

    Given as Pool initargs, a payload larger than the pipe buffer (the guides and run
    parameters) makes each new process start only once the previous one has read it, i.e.
    after its Python start-up and imports: ~0.5 s per worker, one after the other. Written
    to a file, it is pickled once and every worker starts at the same time; a worker that
    the pool starts later (to replace one that died) reads the same file.
    """
    with tempfile.NamedTemporaryFile(prefix="2fast2q_", suffix=".pickle", delete=False) as handle:
        pickle.dump(initargs, handle, protocol=pickle.HIGHEST_PROTOCOL)
    try:
        with WORKER_CONTEXT.Pool(processes=processes, initializer=_receive_initargs,
                                 initargs=(handle.name, initializer)) as pool:
            yield pool
    finally:
        os.remove(handle.name)


def _receive_initargs(path, initializer):
    """Pool initializer of `_worker_pool`: the arguments, read from its temporary file."""
    with open(path, "rb") as handle:
        initializer(*pickle.load(handle))


# What reading a truncated or corrupted .gz file raises (isal errors are not zlib errors)
CORRUPT_GZIP_ERRORS = (EOFError, BadGzipFile, zlib.error, isal_zlib.error)


def _delimiter_quality_ok(qual, position, delimiter, failing_characters):
    """True when no base of the delimiter found at `position` has a failing quality."""
    if not failing_characters:  # no Phred filter on the delimiter
        return True
    window = str(qual[position:position + delimiter.size], "latin-1")  # never fails on odd bytes
    return failing_characters.isdisjoint(window)


# Why a delimiter search gave no feature (the read statistics count the two separately)
NOT_FOUND = "not found"        # a delimiter is missing from the read
LOW_QUALITY = "low quality"    # the delimiter was found, but a base of it failed the Phred filter


def _delimiter_search(codes, mismatches, failing_characters):
    """
    How one delimiter is searched, prepared once per run: (codes, exact, mismatches,
    failing quality bytes). `exact` is the delimiter's codes as bytes when it is found
    with bytes.find in the read's codes (no mismatches allowed and no N, which never
    matches; the same answer as border_finder), otherwise None (border_finder).
    """
    exact = codes.tobytes() if mismatches == 0 and N_CODE not in codes else None
    return codes, exact, mismatches, "".join(failing_characters).encode("latin-1")


def locate_feature(read_bin, qual, param, i=0, codes=None):
    """
    Locate feature i of a read using its upstream and/or downstream delimiters.

    The first occurrence of each delimiter is used; the downstream delimiter is
    searched after the upstream one.

    Parameters
    ----------
    read_bin : numpy.ndarray or None
        Read encoded with `seq2bin` (may be None when `codes` is given and every
        delimiter is searched for an exact match).
    qual : bytes
        The read's quality string.
    param : dict
        Run parameters prepared by `prepare_extraction` (delimiter_searches), or a
        dictionary with the eight keys of `sequence_tinder`.
    i : int, optional
        Which delimiter pair to use (default 0).
    codes : bytes, optional
        The read's base codes as bytes (`seq2bin(read, strict=False).tobytes()`).

    Returns
    -------
    tuple
        (start, end, None) for the feature's position in the read, or
        (None, None, NOT_FOUND / LOW_QUALITY) when there is no usable delimiter.
    """
    searches = param.get('delimiter_searches')
    if searches is None:
        return _locate_with_keys(read_bin, qual, param, i)
    upstream, downstream, length = searches[i]
    if codes is None:
        codes = read_bin.tobytes()

    if upstream is not None:
        delimiter, exact, mismatches, failing = upstream
        if exact is not None:
            found = codes.find(exact)
            if found < 0:
                return None, None, NOT_FOUND
        else:
            found = border_finder(delimiter, read_bin, mismatches)
            if found is None:
                return None, None, NOT_FOUND
        if failing:  # bytes.translate deletes the failing quality bytes
            window = qual[found:found + delimiter.size]
            if len(window.translate(None, failing)) != len(window):
                return None, None, LOW_QUALITY
        start = place = found + delimiter.size
        if downstream is None:
            return start, start + length, None
    else:
        start, place = None, length  # downstream delimiter only (see _locate_with_keys)

    delimiter, exact, mismatches, failing = downstream
    if exact is not None and place >= 0:
        end = codes.find(exact, place)
        if end < 0:
            return None, None, NOT_FOUND
    else:
        end = border_finder(delimiter, read_bin, mismatches, place)
        if end is None:
            return None, None, NOT_FOUND
    if failing:
        window = qual[end:end + delimiter.size]
        if len(window.translate(None, failing)) != len(window):
            return None, None, LOW_QUALITY
    return (end - length if start is None else start), end, None


def _locate_with_keys(read_bin, qual, param, i):
    """`locate_feature` for a dictionary built by hand with the eight keys of `sequence_tinder`."""
    upstream = param['upstream_bin'][i] if param['upstream'] is not None else None
    downstream = param['downstream_bin'][i] if param['downstream'] is not None else None

    if upstream is not None:
        found = border_finder(upstream, read_bin, param['miss_search_up'])
        if found is None:
            return None, None, NOT_FOUND
        if not _delimiter_quality_ok(qual, found, upstream, param['quality_set_up']):
            return None, None, LOW_QUALITY
        start = found + upstream.size
        if downstream is None:
            return start, start + _component_read_length(param, i), None
        end = border_finder(downstream, read_bin, param['miss_search_down'], start_place=start)
    else:
        # Downstream delimiter only: the feature is the `length` bases before it, so only
        # delimiter positions with that much read in front of them can be valid.
        length = _component_read_length(param, i)
        end = border_finder(downstream, read_bin, param['miss_search_down'], start_place=length)
        start = None if end is None else end - length
    if end is None:
        return None, None, NOT_FOUND
    if not _delimiter_quality_ok(qual, end, downstream, param['quality_set_down']):
        return None, None, LOW_QUALITY
    return start, end, None


def sequence_tinder(read_bin, qual, param, i=0):
    """
    Find the bases between an upstream and a downstream delimiter (flank) in a read.

    Other programs call it with a `param` built by hand: keep the signature,
    the eight keys and the results stable within a major version.

    Parameters
    ----------
    read_bin : numpy.ndarray
        The read encoded with `seq2bin` (strict or not).
    qual : bytes
        The read's quality string.
    param : dict
        upstream, downstream : str
            The flank sequences. Both are expected.
        upstream_bin, downstream_bin : list of numpy.ndarray
            The flanks encoded with `seq2bin`; item `i` is used.
        miss_search_up, miss_search_down : int
            Mismatches allowed in each flank (N always counts as one).
        quality_set_up, quality_set_down : set of str
            Quality characters that fail; a flank with such a base is rejected.
            An empty set turns the filter off.
        These eight keys are all that is needed; the dictionary is not modified.
    i : int, optional
        Which flank pair to use when the lists hold several (default 0).

    Returns
    -------
    tuple
        (start, end): the bases between the flanks are read[start:end]. The first
        upstream match is used and the downstream flank is searched after it, so
        flanks side by side give start == end. (None, None) when a flank is not
        found or fails the quality filter.
    """
    start, end, _ = _locate_with_keys(read_bin, qual, param, i)
    return start, end


def run_progress_bar(total_bytes, description, enabled):
    """
    The single progress bar of a run, measured in input bytes (shows % and time left).
    Fixed width and set apart by blank lines from the status messages; close it with
    finish_progress_bar so the final line (with the total time) stays on screen.
    """
    if enabled:
        print()
    return tqdm(total=total_bytes, desc=description, disable=not enabled, leave=True, colour="green",
                bar_format="   {desc}  {bar:30}  {percentage:3.0f}%  {elapsed} elapsed, {remaining} left")


def finish_progress_bar(pbar):
    """Complete and close the run's progress bar."""
    enabled = not pbar.disable  # read before close(), which sets disable=True
    pbar.update(pbar.total - pbar.n)
    pbar.close()
    if enabled:
        print()


def _compressed_position(handle):
    """Bytes of the input file consumed so far (the compressed position for .gz input)."""
    return (handle.fileobj if hasattr(handle, "fileobj") else handle).tell()


def fastq_parser(current, features, reads_stats, fixed_start, param, raw, binary_features=None):
    """
    Extract, quality-filter and count the features of every read in `current`.

    `current` is any iterable of FASTQ lines (an open file, or a list of lines
    in file-split mode). `binary_features` may be passed in when the guide
    index is already built by the caller. Each read contributes one feature
    per search iteration, joined with ':' into the read's feature key.

    Counter mode: a read whose features were all found and passed quality is
    matched against the full guides. With several features per read, a read that
    matches no full guide (or has features that failed) falls back to the
    standalone single-component guides: each passing feature is matched on its
    own, and the read is assigned only if exactly one standalone guide matches.
    Extract and Count mode uses a read only when every feature passed.

    A read that is not used counts as "not found" when a feature could not be
    extracted (delimiter missing, feature cut off by the read end, or empty), and
    otherwise as "did not pass quality filtering".
    """
    mismatch = list(range(1, param['miss'] + 1))
    local_read_stats = {
        "reads": 0,
        "perfect_counter": 0,
        "imperfect_counter": 0,
        "non_aligned_counter": 0,
        "quality_failed": 0,
        "not_found": 0,
    }
    counter_mode = param['Running Mode'] == 'C'
    if counter_mode and binary_features is None:
        binary_features = binary_converter(features, max_mismatch=param['miss'])
    low_quality = "".join(param['quality_set']).encode("latin-1")  # bytes.translate deletes these
    fixed_windows = list(zip(param['start_positioning'], param['end_positioning'])) if fixed_start else None
    # The read's codes as a NumPy array are only needed by delimiters searched with mismatches.
    need_array = not fixed_start and any(search is not None and search[1] is None
                                         for upstream, downstream, _ in param['delimiter_searches']
                                         for search in (upstream, downstream))
    iterations = range(param['search_iterations'])
    required_parts = param['search_iterations']
    standalone_fallback = counter_mode and required_parts > 1 and any(":" not in key for key in features)

    def lookup(sequence):
        if sequence in features and "N" not in sequence:
            return sequence, 0
        return find_guide(sequence, mismatch, reads_stats, binary_features)

    def standalone_guide(parts):
        """The single standalone guide matched by the passing features, or None."""
        matches = {}
        for part in parts:
            found = lookup(part.upper().decode("latin-1"))
            if found is not None:
                guide, level = found
                matches[guide] = min(level, matches.get(guide, level))
        return next(iter(matches.items())) if len(matches) == 1 else None

    reads = perfect = imperfect = non_aligned = quality_failed = not_found = 0
    lines = iter(current)
    try:
        for _, sequence, _, quality in zip(lines, lines, lines, lines):
            reads += 1
            sequence = sequence.rstrip()
            quality = quality.rstrip()

            missing = False  # a feature could not be extracted (as opposed to failing quality)
            if fixed_start:
                windows = fixed_windows
            else:
                codes = sequence.translate(_READ_CODES)  # as seq2bin(sequence, strict=False)
                read_bin = np.frombuffer(codes, dtype=np.uint8) if need_array else None
                windows = []
                for i in iterations:
                    start, end, problem = locate_feature(read_bin, quality, param, i, codes)
                    if problem is None:
                        windows.append((start, end))
                    elif problem is NOT_FOUND:
                        missing = True

            parts = []
            for start, end in windows:
                if end > len(sequence) or end == start:
                    # cut off by the read end (unreliable) or empty (delimiters side by side)
                    missing = True
                    continue
                window_quality = quality[start:end]
                if len(window_quality.translate(None, low_quality)) == len(window_quality):
                    parts.append(sequence[start:end])

            complete = len(parts) == required_parts
            if not counter_mode:
                if complete:
                    seq = b":".join(parts).upper().decode("latin-1")
                    if seq in features:
                        features[seq].counts += 1
                    else:
                        features[seq] = Features(seq, 1)
                    perfect += 1
                elif missing:
                    not_found += 1
                else:
                    quality_failed += 1
            else:
                assigned = None
                if complete:
                    seq = b":".join(parts).upper().decode("latin-1")
                    if seq in features and "N" not in seq:  # exact full-length match: the common case
                        features[seq].counts += 1
                        perfect += 1
                        continue
                    assigned = find_guide(seq, mismatch, reads_stats, binary_features)
                if assigned is None and standalone_fallback and parts:
                    assigned = standalone_guide(parts)
                if assigned is not None:
                    features[assigned[0]].counts += 1
                    if assigned[1] == 0:
                        perfect += 1
                    else:
                        imperfect += 1
                elif complete:
                    non_aligned += 1
                elif missing:
                    not_found += 1
                else:
                    quality_failed += 1

    except CORRUPT_GZIP_ERRORS:
        colourful_errors("WARNING", f"{raw} is an incomplete or corrupted gzip file. Only partial processing might have occurred.")

    finally:
        local_read_stats["reads"] += reads
        local_read_stats["perfect_counter"] += perfect
        local_read_stats["imperfect_counter"] += imperfect
        local_read_stats["non_aligned_counter"] += non_aligned
        local_read_stats["quality_failed"] += quality_failed
        local_read_stats["not_found"] += not_found

    return features, reads_stats, local_read_stats


def _fastq_blocks(handle, block_size=None):
    """
    Yield byte blocks from a FASTQ stream, each holding only whole 4-line records.

    Blocks are filled from small reads so that, if the file turns out to be truncated
    or corrupted, the whole records read before the error are still yielded (as in
    whole-file mode) before the error is raised again.
    """
    block_size = block_size or SPLIT_BLOCK_BYTES
    leftover = b""
    finished = False
    while not finished:
        pieces, size, error = [leftover], len(leftover), None
        while True:  # read at least once, even if the leftover alone fills a block
            try:
                piece = handle.read1(SPLIT_READ_BYTES)  # read1: data already decompressed is never lost
            except CORRUPT_GZIP_ERRORS as exc:
                error = exc
                break
            if not piece:
                finished = True
                break
            pieces.append(piece)
            size += len(piece)
            if size >= block_size:
                break
        data = b"".join(pieces)
        partial_lines = data.count(b"\n") % 4
        cut = len(data)
        for _ in range(partial_lines + 1):  # step back to the end of the last whole record
            cut = data.rfind(b"\n", 0, cut)
            if cut < 0:
                break
        if cut >= 0:
            yield data[:cut + 1]
            leftover = data[cut + 1:]
        else:
            leftover = data
        if error is not None:
            raise error
    if leftover.strip():
        yield leftover


def _init_split_worker(features, param, fixed_start, reads_stats):
    """Pool initializer: build the guide index once per worker, keep caches per worker."""
    set_quiet(param.get("quiet", False))
    _split_worker.update(
        features=features,
        param=param,
        fixed_start=fixed_start,
        reads_stats=reads_stats,
        index=binary_converter(features, max_mismatch=param['miss'])
        if param['Running Mode'] == 'C' else None,
    )


def _process_split_block(block):
    """Count one block of FASTQ records; return ({feature: count}, read stats)."""
    worker = _split_worker
    counter_mode = worker["index"] is not None
    features = worker["features"] if counter_mode else {}
    _, _, stats = fastq_parser(block.split(b"\n"), features, worker["reads_stats"],
                               worker["fixed_start"], worker["param"], None,
                               binary_features=worker["index"])
    counts = {}
    for sequence, feature in features.items():
        if feature.counts:
            counts[sequence] = feature.counts
            feature.counts = 0  # worker features are reused for the next block
    return counts, stats


def split_worker_count(cpu):
    """Workers worth using in file-split mode: at most what the feeder can keep busy."""
    physical_cores = psutil.cpu_count(logical=False) or cpu
    return max(1, min(cpu, SPLIT_MAX_WORKERS, physical_cores - 1))


def single_file_reads_binner(i, current, features, reads_stats, fixed_start, param, raw):
    """
    Process one FASTQ file in parallel by splitting it into blocks of whole records.

    The main process only decompresses and cuts the stream; workers parse, filter
    and match. Each worker builds the guide index once and keeps its own
    passed/failed caches. At most 2 x workers blocks are in flight, so reading and
    processing overlap while memory stays bounded.

    Returns
    -------
    tuple
        (features with counts for this file, reads_stats, sample read statistics)
    """
    sample_read_stats = {
        "reads": 0,
        "perfect_counter": 0,
        "imperfect_counter": 0,
        "non_aligned_counter": 0,
        "quality_failed": 0,
        "not_found": 0,
    }
    features_total = {sequence: Features(feature.name, 0) for sequence, feature in features.items()}

    pbar = run_progress_bar(os.path.getsize(raw), f"Processing file {i+1} of "
                            f"{param['sequencing_files']['len_files']}", param['Progress bar'])

    def collect(async_result):
        counts, stats = async_result.get()
        for key in sample_read_stats:
            sample_read_stats[key] += stats[key]
        for sequence, count in counts.items():
            if sequence in features_total:
                features_total[sequence].counts += count
            else:
                features_total[sequence] = Features(sequence, count)
        pbar.update(_compressed_position(current) - pbar.n)

    workers = split_worker_count(param["cpu"])
    pending = deque()
    with _worker_pool(workers, _init_split_worker, (features, param, fixed_start, reads_stats)) as pool:
        try:
            for block in _fastq_blocks(current):
                pending.append(pool.apply_async(_process_split_block, (block,)))
                if len(pending) >= 2 * workers:
                    collect(pending.popleft())
        except CORRUPT_GZIP_ERRORS:
            colourful_errors("WARNING", f"{raw} is an incomplete or corrupted gzip file. Only partial processing might have occurred.")
        while pending:
            collect(pending.popleft())

    finish_progress_bar(pbar)
    return features_total, reads_stats, sample_read_stats


def prepare_extraction(param):
    """
    Store in `param` where features are taken from in each read: the fixed
    windows (start_positioning / end_positioning) or the encoded delimiters
    (upstream_bin / downstream_bin) and how each is searched (delimiter_searches),
    and the number of features per read (search_iterations). Returns True for
    fixed positions.
    """
    if param['upstream'] is None and param['downstream'] is None:
        param['start_positioning'] = [int(n) for n in param['start'].split(",")]
        param['end_positioning'] = [
            start + _component_read_length(param, component_index)
            for component_index, start in enumerate(param['start_positioning'])
        ]
        param['search_iterations'] = len(param['start_positioning'])
        return True

    pairs, searches = {}, {}
    for key, mismatches, failing in (("upstream", "miss_search_up", "quality_set_up"),
                                     ("downstream", "miss_search_down", "quality_set_down")):
        if param[key] is not None:
            param[f"{key}_bin"] = [seq2bin(sequence.upper()) for sequence in param[key].split(",")]
            searches[key] = [_delimiter_search(codes, int(param[mismatches]), param[failing])
                             for codes in param[f"{key}_bin"]]
            pairs[key] = len(param[f"{key}_bin"])
    if len(set(pairs.values())) > 1:
        raise Fast2QError("Up and Downstream sequences must be submitted in concurrent pairs, separated by ','. "
                          f"You submitted {pairs['downstream']} downstream sequences and {pairs['upstream']} upstream sequences.")
    param['search_iterations'] = max(pairs.values())
    # Per feature: (upstream search, downstream search, feature length when one delimiter is missing)
    param['delimiter_searches'] = [
        (searches["upstream"][i] if "upstream" in searches else None,
         searches["downstream"][i] if "downstream" in searches else None,
         _component_read_length(param, i) if len(searches) == 1 else None)
        for i in range(param['search_iterations'])
    ]
    return False


def reads_counter(i, raw, features, param, reads_stats, binary_features=None):
    """
    Count the features of one FASTQ or FASTQ.gz file.

    A single file in file-split mode is spread over worker processes
    (single_file_reads_binner); otherwise the file is read in this process.

    Parameters
    ----------
    i : int
        Index of the file in the run (for the progress bar).
    raw : str
        Path to the FASTQ(.gz) file.
    features : dict
        {sequence: Features}; in Extract and Count mode new sequences are added.
    param : dict
        Run parameters.
    reads_stats : dict
        Passed/failed read caches shared across the files of a worker.
    binary_features : optional
        Prebuilt guide index (built here when not given).

    Returns
    -------
    tuple
        (features with counts, reads_stats, read statistics)
    """
    fixed_start = prepare_extraction(param)
    opener = igzip.open if str(raw).endswith(".gz") else open
    with opener(raw, "rb") as current:
        if param['big_file_split']:
            return single_file_reads_binner(i, current, features, reads_stats, fixed_start, param, raw)
        return fastq_parser(current, features, reads_stats, fixed_start, param, raw, binary_features)
