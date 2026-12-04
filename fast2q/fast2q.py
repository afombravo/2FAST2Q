"""2FAST2Q pipeline: process every sequencing file and compile the results."""
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

from .config import initializer, input_parser
from .fastq_io import WORKER_CONTEXT, finish_progress_bar, reads_counter, run_progress_bar
# Documented library API (see README): `from fast2q.fast2q import seq2bin, border_finder, sequence_tinder`
from .fastq_io import sequence_tinder  # noqa: F401
from .sequence import border_finder, seq2bin  # noqa: F401
from .inputs import Features, extraction_positions, features_loader, path_parser, warn_unmatchable_guides
from .matching import binary_converter, configure_feature_lengths
from .errors import Fast2QError
from .reporting import colourful_errors, compiling, csv_writer, set_quiet


def sample_name(path):
    """Sample name of a sequencing file: the file name without .gz and .fastq."""
    name = Path(path).name
    for suffix in (".gz", ".fastq"):
        if name.endswith(suffix):
            name = name[:-len(suffix)]
    return name


def format_duration(seconds):
    """Running time as written to the per-sample statistics (e.g. '2.5 minutes')."""
    if seconds > 3600:
        return f"{round(seconds / 3600, 2)} hours"
    if seconds > 60:
        return f"{round(seconds / 60, 2)} minutes"
    return f"{round(seconds, 2)} seconds"


def stats_line(name, timing, stats):
    """The statistics line at the top of a per-sample *_reads.csv (parsed by reporting.STATS_LINE)."""
    aligned = stats["perfect_counter"] + stats["imperfect_counter"]
    return (f"#script ran in {timing} for file {name}. {aligned} reads out of {stats['reads']} were aligned. "
            f"{stats['perfect_counter']} were perfectly aligned. {stats['imperfect_counter']} were aligned with mismatch. "
            f"{stats['non_aligned_counter']} passed quality filtering but were not aligned. "
            f"{stats['quality_failed']} did not pass quality filtering. "
            f"{stats['not_found']} had no feature found.")


def aligner(i, raw, features, param, reads_stats, binary_features=None):
    """Count one sequencing file and write its per-sample <name>_reads.csv."""
    started = time.perf_counter()
    features, reads_stats, sample_stats = reads_counter(i, raw, features, param, reads_stats, binary_features)
    timing = format_duration(time.perf_counter() - started)
    name = sample_name(raw)
    if not param['Progress bar']:
        colourful_errors("INFO", f"Sample {name} was processed in {timing}")

    rows = [[feature.name, feature.counts] for feature in features.values()]
    try:
        rows.sort(key=lambda row: int(row[0]))  # numeric feature names in numeric order
    except ValueError:
        rows.sort(key=lambda row: row[0])
    csv_writer(os.path.join(param["directory"], f"{name}_reads.csv"),
               [[stats_line(name, timing, sample_stats)], ["#Feature", "Reads"]] + rows)


_file_worker = {}


def _init_file_worker(features, param):
    """Pool initializer for multi-file mode: guide index and read caches live per worker."""
    set_quiet(param.get("quiet", False))
    _file_worker.update(
        features=features,
        param=param,
        reads_stats={"failed_reads": set(), "passed_reads": {}},
        index=binary_converter(features, max_mismatch=param['miss'])
        if param['Running Mode'] == 'C' else None,
    )


def _align_file(task):
    """Process one whole file inside a multi-file worker; returns the file path."""
    i, raw = task
    worker = _file_worker
    features = {sequence: Features(feature.name, 0) for sequence, feature in worker["features"].items()}
    aligner(i, raw, features, worker["param"], worker["reads_stats"], binary_features=worker["index"])
    return raw


def aligner_mp_dispenser(features, param):
    """
    Process every sequencing file.

    File-split mode handles one file at a time, splitting it across workers.
    Otherwise each worker handles whole files; all files are queued at once,
    largest first, so no worker waits for a slower file in the same batch.
    """
    os.makedirs(param["directory"], exist_ok=True)
    files = param['sequencing_files']['files']
    colourful_errors("INFO", f"Processing {param['sequencing_files']['len_files']} files. Please hold.")

    if param['big_file_split']:
        reads_stats = {"failed_reads": set(), "passed_reads": {}}
        for i, file in enumerate(files):
            aligner(i, file, features, param, reads_stats)
        return

    sizes = {file: os.path.getsize(file) for file in files}
    tasks = list(reversed(list(enumerate(files))))  # files are sorted smallest first: largest first
    with WORKER_CONTEXT.Pool(processes=min(param["cpu"], len(files)), initializer=_init_file_worker,
                             initargs=(features, param)) as pool:
        pbar = run_progress_bar(sum(sizes.values()), f"0/{len(files)} files", param['Progress bar'])
        for done, raw in enumerate(pool.imap_unordered(_align_file, tasks), start=1):  # re-raises worker errors
            pbar.update(sizes[raw])
            pbar.set_description_str(f"{done}/{len(files)} files")
        finish_progress_bar(pbar)


def check_unique_sample_names(files):
    """Raise Fast2QError when two files would get the same sample name (e.g. S1.fastq and S1.fastq.gz)."""
    names = [sample_name(path) for path in files]
    repeated = sorted({name for name in names if names.count(name) > 1})
    if repeated:
        raise Fast2QError(f"Several files would get the same sample name: {', '.join(repeated)}")


def file_sizer_split(param):
    """
    Find the sequencing files and choose how to parallelise them.

    Several files: each worker processes whole files. A single file: it is split
    into blocks across workers (see fastq_io.single_file_reads_binner).
    """
    if param["test_mode"] or os.path.isfile(param["seq_files"]):
        path = str(param["seq_files"])
        files = [(path, os.path.getsize(path))]
    else:
        files = path_parser(param["seq_files"], ["*.gz", "*.fastq"])
        check_unique_sample_names([path for path, _ in files])

    param['big_file_split'] = len(files) == 1 and param["cpu"] > 1

    param["sequencing_files"] = {"len_files": len(files), "files": [path for path, _ in files]}
    return param


def _ensure_printable_output():
    """Write UTF-8 when output is redirected to a file or pipe whose encoding cannot show the banner.

    Interactive consoles already handle Unicode; a redirected stream on Windows defaults to the
    legacy code page (e.g. cp1252), where printing the banner would crash before the run starts.
    """
    for stream in (sys.stdout, sys.stderr):
        try:
            "█".encode(stream.encoding or "ascii")
        except (UnicodeEncodeError, LookupError):
            try:
                stream.reconfigure(encoding="utf-8")
            except (AttributeError, ValueError):
                pass


def main():
    """Run 2FAST2Q from the command line or graphical interface; input problems end with a message."""
    _ensure_printable_output()
    try:
        run(initializer(input_parser()))
    except Fast2QError as error:
        colourful_errors("FATAL", f"{error}\n")
        sys.exit(1)


def run(param):
    """Count every file and compile the results for a fully prepared parameter set."""
    features = {}
    if param['Running Mode'] == 'C':
        features = features_loader(param["feature"])
        warn_unmatchable_guides(features, extraction_positions(param), param["miss"])
    configure_feature_lengths(param, features)
    param = file_sizer_split(param)

    aligner_mp_dispenser(features, param)
    compiling(param)


if __name__ == "__main__":
    mp.freeze_support()  # required to run multiprocessing in a frozen Windows .exe
    main()
