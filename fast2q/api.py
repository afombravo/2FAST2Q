"""
Python interface to 2FAST2Q.

    import fast2q

    result = fast2q.count("fastq_folder/", guides="guides.csv", mismatches=1)
    result.counts_df          # features x samples (pandas), or result.counts (numpy)
    result.write("results/")  # the usual CSV files, figures and MultiQC files

    index = fast2q.GuideIndex("guides.csv", max_mismatches=1)
    index.match("AATAGCATAGAAATCATACA")

    fast2q.check_library("guides.csv", max_mismatches=1)

    extractor = fast2q.Extractor(upstream="CACCG", length=20)
    extractor.extract("TTCACCGAATAGCATAGAAATCATACAGG")

Nothing is printed and nothing calls sys.exit: problems raise Fast2QError and
non-fatal issues (e.g. duplicate guide names) are issued as Fast2QWarning.

`count` starts worker processes: in a script, call it under
`if __name__ == "__main__":`; notebooks need no guard.
"""
import dataclasses
import os
import tempfile
from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np

from .config import cpu_counter, phred_failing_characters, validate_options, version
from .errors import Fast2QError
from .fast2q import aligner_mp_dispenser, check_unique_sample_names
from .fastq_io import fastq_parser, prepare_extraction
from .inputs import extraction_positions, features_from_pairs, features_loader, path_parser, warn_unmatchable_guides
from .matching import _seed_candidate_rows, binary_converter, configure_feature_lengths, find_guide
from .plots import library_metrics
from .reporting import collect_samples, quiet, run_stats, sample_summaries, write_counts_table
from .sequence import _encode_feature_segments, _mismatch_count

__all__ = ["Settings", "CountResult", "count", "GuideIndex", "Match", "check_library", "Conflict", "Extractor"]


def _joined(value):
    """None, a single value, or several values (one per extracted feature) as a ','-joined string."""
    if value is None or isinstance(value, str):
        return value
    if isinstance(value, int):
        return str(value)
    return ",".join(str(item) for item in value)


@dataclass
class Settings:
    """
    Run settings, with the same defaults as the command line.

    mode : "count" (assign reads to guides) or "extract" (count every extracted sequence)
    mismatches : mismatches allowed between a read and a guide (count mode)
    min_quality : minimum Phred score of every extracted base
    start : start position(s) of the feature(s) in the read, e.g. 0 or [0, 30]
    length : feature length; None infers it from the guides (count) or uses 20 (extract)
    upstream, downstream : delimiter sequence(s), one per feature
    upstream_mismatches, downstream_mismatches : mismatches allowed in the delimiters
    upstream_min_quality, downstream_min_quality : minimum Phred score in the delimiters
    cpus : worker processes; None uses the available CPUs minus two
    progress : show the progress bar
    """

    mode: str = "count"
    mismatches: int = 0
    min_quality: int = 30
    start: object = 0
    length: object = None
    upstream: object = None
    downstream: object = None
    upstream_mismatches: int = 0
    downstream_mismatches: int = 0
    upstream_min_quality: int = 30
    downstream_min_quality: int = 30
    cpus: object = None
    progress: bool = False

    def to_param(self):
        """The internal parameter dictionary used by the counting engine."""
        if self.mode not in ("count", "extract"):
            raise Fast2QError(f"mode must be 'count' or 'extract', not {self.mode!r}")
        param = {
            "Running Mode": "C" if self.mode == "count" else "EC",
            "miss": int(self.mismatches),
            "phred": int(self.min_quality),
            "start": _joined(self.start),
            "length": None if self.length is None else int(self.length),
            "upstream": _joined(self.upstream),
            "downstream": _joined(self.downstream),
            "miss_search_up": int(self.upstream_mismatches),
            "miss_search_down": int(self.downstream_mismatches),
            "qual_up": int(self.upstream_min_quality),
            "qual_down": int(self.downstream_min_quality),
            "Progress bar": bool(self.progress),
            "cpu": cpu_counter({"cpu": False if self.cpus is None else int(self.cpus)}),
            "quiet": True,
            "test_mode": False,
            "delete": True,
            "out_file_name": "compiled",
            "version": version,
        }
        if param["length"] is None and param["Running Mode"] == "EC":
            param["length"] = 20
        param["quality_set"] = phred_failing_characters(param["phred"])
        param["quality_set_up"] = phred_failing_characters(param["qual_up"])
        param["quality_set_down"] = phred_failing_characters(param["qual_down"])
        return validate_options(param)


def _settings(settings, options):
    if settings is None:
        return Settings(**options)
    return dataclasses.replace(settings, **options) if options else settings


def _load_guides(guides):
    """Guides from a CSV path, a {name: sequence} mapping, or a list of sequences."""
    if guides is None:
        raise Fast2QError("Guides are needed in count mode (a CSV path, a {name: sequence} mapping or a list of sequences).")
    if isinstance(guides, (str, os.PathLike)):
        return features_loader(str(guides))
    if isinstance(guides, Mapping):
        pairs = guides.items()
    else:
        pairs = [(sequence, sequence) for sequence in guides]
    return features_from_pairs([(name, sequence, f"guide {name!r}", False) for name, sequence in pairs])


def _sequencing_files(source):
    """FASTQ paths from a folder, a single file, or a list of files, smallest first."""
    if isinstance(source, (str, os.PathLike)):
        source = str(source)
        source = [path for path, _ in path_parser(source, ["*.gz", "*.fastq"])] if os.path.isdir(source) else [source]
    files = [str(path) for path in source]
    for path in files:
        if not os.path.isfile(path):
            raise Fast2QError(f"Sequencing file or folder not found: {path}")
    if not files:
        raise Fast2QError("No sequencing files were given.")
    check_unique_sample_names(files)
    return sorted(files, key=os.path.getsize)


@dataclass
class CountResult:
    """
    Counts of one run.

    samples : sample names (one per file)
    features : feature names (guide names, or sequences in extract mode)
    counts : numpy array, features x samples
    stats : one dict per sample: reads, aligned, perfect, mismatch, not_aligned,
            quality_failed, not_found, zero_features, gini, median_reads
    settings : the Settings used
    """

    samples: list
    features: list
    counts: np.ndarray
    stats: list
    settings: Settings
    _param: dict = field(repr=False, default=None)
    _summaries: list = field(repr=False, default=None)

    @property
    def counts_df(self):
        """Counts as a pandas DataFrame (features as rows, samples as columns)."""
        return _pandas().DataFrame(self.counts, index=self.features, columns=self.samples)

    @property
    def stats_df(self):
        """Per-sample statistics as a pandas DataFrame (one row per sample)."""
        return _pandas().DataFrame(self.stats).set_index("sample")

    def write(self, folder, name="compiled"):
        """
        Write the usual output files into `folder`: <name>.csv, <name>_stats.csv,
        the QC figures and the MultiQC files. Returns the folder path.
        """
        folder = str(folder)
        os.makedirs(folder, exist_ok=True)
        param = dict(self._param, directory=folder, out_file_name=name)
        raw_stats = [{key: str(value) for key, value in summary.items()} for summary in self._summaries]
        run_stats(param, self.samples, raw_stats, self.counts)
        write_counts_table(os.path.join(folder, f"{name}.csv"), self.samples, self.features, self.counts)
        return folder


def _pandas():
    try:
        import pandas
    except ImportError as error:
        raise ImportError("counts_df and stats_df need pandas: python -m pip install pandas") from error
    return pandas


def count(sequencing_files, guides=None, settings=None, **options):
    """
    Count features in FASTQ files.

    Parameters
    ----------
    sequencing_files : str, path or list
        A folder (every .fastq / .fastq.gz in it), a single file, or a list of files.
        Each file is one sample, named after the file.
    guides : str, path, mapping or list, optional
        Guide CSV path, {name: sequence} mapping or list of sequences (count mode).
    settings : Settings, optional
        Run settings; keyword `options` override individual fields,
        e.g. count(folder, guides, mismatches=2, start=[0, 30]).

    Returns
    -------
    CountResult
    """
    settings = _settings(settings, options)
    param = settings.to_param()
    with quiet():
        features = {}
        if param["Running Mode"] == "C":
            features = _load_guides(guides)
            warn_unmatchable_guides(features, extraction_positions(param), param["miss"])
        configure_feature_lengths(param, features)
        files = _sequencing_files(sequencing_files)
        param["sequencing_files"] = {"len_files": len(files), "files": files}
        param["big_file_split"] = len(files) == 1 and param["cpu"] > 1
        with tempfile.TemporaryDirectory(prefix="2fast2q_") as directory:
            param["directory"] = directory
            aligner_mp_dispenser(features, param)
            names, raw_stats, feature_names, counts, _ = collect_samples(directory)
        param.pop("directory")

    summaries = sample_summaries(names, raw_stats)
    stats = [
        {"sample": summary["name"],
         **{key: summary[key] for key in
            ("reads", "aligned", "perfect", "mismatch", "not_aligned", "quality_failed", "not_found")},
         **{key: metric[key] for key in ("zero_features", "gini", "median_reads")}}
        for summary, metric in zip(summaries, library_metrics(np.asarray(counts, dtype=float).reshape(-1, len(names))))
    ]
    return CountResult(samples=names, features=feature_names, counts=counts, stats=stats, settings=settings,
                       _param=param, _summaries=summaries)


@dataclass(frozen=True)
class Match:
    """A guide assigned to a sequence: its name, its sequence, and the mismatches needed."""

    name: str
    sequence: str
    mismatches: int


class GuideIndex:
    """
    Guides indexed for matching, with exactly the rules used when counting:
    mismatch levels are tried in order (exact first), the first level with a match
    decides, the longest matching guide wins, and a tie means no match. N always
    counts as a mismatch. Guides shorter than the sequence may match anywhere inside it.

    guides : guide CSV path, {name: sequence} mapping, or list of sequences
    max_mismatches : mismatches allowed
    """

    def __init__(self, guides, max_mismatches=0):
        with quiet():
            self._features = _load_guides(guides)
        self.max_mismatches = int(max_mismatches)
        self._index = binary_converter(self._features, max_mismatch=self.max_mismatches)
        self._cache = {"failed_reads": set(), "passed_reads": {}}

    def __len__(self):
        return len(self._features)

    def match(self, sequence):
        """The Match for `sequence` (features joined with ':'), or None (no match or a tie)."""
        sequence = str(sequence).replace(" ", "").upper()
        if sequence in self._features and "N" not in sequence:
            return Match(self._features[sequence].name, sequence, 0)
        found = find_guide(sequence, list(range(1, self.max_mismatches + 1)), self._cache, self._index)
        if found is None:
            return None
        guide, mismatches = found
        return Match(self._features[guide].name, guide, mismatches)


@dataclass(frozen=True)
class Conflict:
    """
    Two guides close enough to compete for the same reads.

    mismatches : number of bases by which the two guides differ (for a nested pair: between the
                  shorter guide and the best-matching stretch of the longer one)
    nested : True when the guides differ in length (the shorter lies inside the longer)
    risk : what can happen to reads of these guides at the checked mismatch setting:
           "wrong guide or discarded" (the guides differ by fewer than 2 x m bases, so a
           read with errors can end up closer to the other guide) or "discarded (tie)"
           (they differ by exactly 2 x m bases: a read with m errors can be equally close
           to both and is then discarded, never assigned to the wrong guide). Nested pairs
           are always "wrong guide or discarded": the longest guide wins, so they never tie,
           but a read of the long guide with errors in its extra bases goes to the short one.
    """

    name_a: str
    sequence_a: str
    name_b: str
    sequence_b: str
    mismatches: int
    nested: bool
    risk: str


RISK_WRONG_GUIDE = "wrong guide or discarded"
RISK_TIE = "discarded (tie)"


def _contained_distance(guide_codes, guide_lengths, read_codes, read_lengths, limit):
    """Fewest mismatches of each guide component anywhere inside its read component, summed."""
    total = guide_offset = read_offset = 0
    for guide_length, read_length in zip(guide_lengths, read_lengths):
        best = limit + 1
        for position in range(read_length - guide_length + 1):
            best = min(best, _mismatch_count(guide_codes, read_codes, guide_offset,
                                             read_offset + position, guide_length, limit))
            if best == 0:
                break
        total += best
        if total > limit:
            return total
        guide_offset += guide_length
        read_offset += read_length
    return total


def check_library(guides, max_mismatches=0):
    """
    Find guide pairs that can compete for the same reads when counting with
    `max_mismatches` (the --mismatches setting).

    With m mismatches allowed, a read carrying up to m sequencing errors can be
    confused between two guides that differ by up to 2 x m bases. Each Conflict
    gives the number of differing bases and the risk for reads of those guides:
    "wrong guide or discarded" when they differ by fewer than 2 x m bases, and
    "discarded (tie)" when they differ by exactly 2 x m. Pairs of different lengths
    (variable-length libraries) are reported when the shorter guide lies inside the
    longer one with up to 2 x m differences; their risk is always "wrong guide or discarded".

    Returns
    -------
    list of Conflict, closest pairs first
    """
    with quiet():
        features = _load_guides(guides)
    limit = 2 * int(max_mismatches)
    index = binary_converter(features, max_mismatch=limit)
    conflicts = {}
    for sequence in features:
        read_codes, read_lengths = _encode_feature_segments(sequence)
        for group_lengths, rows in _seed_candidate_rows(index, tuple(sequence.split(":"))).items():
            matrix, keys = index[group_lengths]
            for row in rows:
                other = keys[row]
                if other == sequence or frozenset((sequence, other)) in conflicts:
                    continue
                distance = _contained_distance(matrix[row], group_lengths, read_codes, read_lengths, limit)
                if distance <= limit:
                    nested = group_lengths != read_lengths
                    first, second = sorted((sequence, other), key=lambda key: (len(key), features[key].name))
                    conflicts[frozenset((sequence, other))] = Conflict(
                        features[first].name, first, features[second].name, second,
                        distance, nested,
                        # nested pairs never tie (the longest guide wins), but a read of the long guide
                        # with errors in its extra bases is assigned to the short one
                        RISK_WRONG_GUIDE if distance < limit or nested else RISK_TIE)
    return sorted(conflicts.values(), key=lambda conflict: (conflict.mismatches, conflict.name_a, conflict.name_b))


class Extractor:
    """
    Extract the feature(s) of single reads with the same rules as counting: fixed
    positions or delimiters, full-length features only, and the Phred filters.

    The arguments match Settings (start, length, upstream, downstream,
    upstream_mismatches, downstream_mismatches, min_quality, upstream_min_quality,
    downstream_min_quality). Without `length`, features are 20 bases long.
    """

    def __init__(self, **options):
        allowed = {"start", "length", "upstream", "downstream", "upstream_mismatches", "downstream_mismatches",
                   "min_quality", "upstream_min_quality", "downstream_min_quality"}
        unknown = set(options) - allowed
        if unknown:
            raise TypeError(f"Unknown Extractor option(s): {', '.join(sorted(unknown))}")
        self._param = Settings(mode="extract", cpus=1, **options).to_param()
        self._fixed_start = prepare_extraction(self._param)

    def extract(self, sequence, quality=None):
        """
        The extracted feature(s) of one read (several joined with ':'), or None when a
        feature is not found, is cut off by the read end, or fails the quality filter.
        Without `quality`, every base is treated as high quality.
        """
        sequence = sequence.encode() if isinstance(sequence, str) else bytes(sequence)
        if quality is None:
            quality = b"I" * len(sequence)
        quality = quality.encode() if isinstance(quality, str) else bytes(quality)
        extracted = {}
        fastq_parser([b"@read", sequence, b"+", quality], extracted,
                     {"failed_reads": set(), "passed_reads": {}}, self._fixed_start, self._param, None)
        return next(iter(extracted), None)
