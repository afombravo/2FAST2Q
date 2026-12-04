"""CSV output and run-level statistics and plots."""
import csv
import datetime
import glob
import json
import os
import re
import sys
import warnings
from contextlib import contextmanager
from pathlib import Path

import numpy as np
from colorama import Fore

from .errors import Fast2QWarning

_quiet = False
_PACKAGE_DIR = os.path.normcase(os.path.dirname(os.path.abspath(__file__))) + os.sep


def set_quiet(quiet):
    """Silence console messages (used by the Python API); warnings then become Python warnings."""
    global _quiet
    _quiet = bool(quiet)


@contextmanager
def quiet():
    """Context manager: no console messages inside the block."""
    previous = _quiet
    set_quiet(True)
    try:
        yield
    finally:
        set_quiet(previous)


def _user_stacklevel():
    """Stack level of the first caller outside this package, so a warning points at the user's
    code (e.g. their `fast2q.count(...)` line) rather than at 2FAST2Q internals."""
    level, frame = 2, sys._getframe(2)  # level 1 = colourful_errors; level 2 = whoever called it
    while frame is not None and os.path.normcase(os.path.abspath(frame.f_code.co_filename)).startswith(_PACKAGE_DIR):
        frame = frame.f_back
        level += 1
    return level


def colourful_errors(warning_type, error):
    """Print a color-coded status or error message with a timestamp."""
    if _quiet:
        if warning_type == "WARNING":
            warnings.warn(str(error).strip(), Fast2QWarning, stacklevel=_user_stacklevel())
        return
    warning_colour = Fore.GREEN
    if warning_type == "FATAL":
        warning_colour = Fore.RED
    elif warning_type == "WARNING":
        warning_colour = Fore.YELLOW

    print(
        f"{Fore.BLUE} {datetime.datetime.now().strftime('%c')}{Fore.RESET} "
        f"[{warning_colour}{warning_type}{Fore.RESET}] {error}"
    )


STATS_LINE = re.compile(
    r"#script ran in (?P<time>[\d.]+) (?P<unit>\w+) for file (?P<file>.*)\. "
    r"(?P<aligned>\d+) reads out of (?P<reads>\d+) were aligned\. "
    r"(?P<perfect>\d+) were perfectly aligned\. "
    r"(?P<mismatch>\d+) were aligned with mismatch\. "
    r"(?P<not_aligned>\d+) passed quality filtering but were not aligned\. "
    r"(?P<quality_failed>\d+) did not pass quality filtering\."
    r"(?: (?P<not_found>\d+) had no feature found\.)?"
)
STATS_COLUMNS = [
    "#Sample name", "Running Time", "Running Time unit",
    "Total number of reads in sample",
    "Total number of reads that were aligned",
    "Number of reads that were aligned without mismatches",
    "Number of reads that were aligned with mismatches",
    "Number of reads that passed quality filtering but were not aligned",
    "Number of reads that did not pass quality filtering.",
    "Number of reads where the feature was not found",
    "Number of features with zero reads",
    "Gini index of reads per feature",
    "Median reads per feature",
]


def run_parameters(param):
    """Header lines describing the run, written at the top of the stats file."""
    lines = [f"#2FAST2Q version: {param['version']}"]
    if "used_cmd" in param:
        lines.append(f"#cmd used: {param['used_cmd']}")
    lines += [
        f"#Mismatch: {param['miss']}",
        f"#Phred Score: {param['phred']}",
        f"#Feature Length: {param['length']}",
        f"#Feature start position in the read: {param['start']}",
        f"#Running mode: {param['Running Mode']}",
        f"#Upstream search sequence: {param['upstream']}",
        f"#Downstream search sequence: {param['downstream']}",
        f"#Mismatches in the upstream search sequence: {param['miss_search_up']}",
        f"#Mismatches in the downstream search sequence: {param['miss_search_down']}",
        f"#Minimal Phred-score in the upstream search sequence: {param['qual_up']}",
        f"#Minimal Phred-score in the downstream search sequence: {param['qual_down']}",
    ]
    return lines


def read_sample_file(path):
    """Read one per-sample *_reads.csv: (stats dict or None, [(feature, count), ...])."""
    stats, rows = None, []
    with open(path, newline="") as handle:
        for row in csv.reader(handle):
            if not row:
                continue
            if row[0].startswith("#"):
                match = STATS_LINE.match(row[0])
                if match:
                    stats = match.groupdict()
                continue
            rows.append((row[0], int(row[1])))
    return stats, rows


def collect_samples(directory):
    """
    Read the per-sample *_reads.csv files of a run.

    Returns
    -------
    tuple
        (sample names, per-sample stats dicts, feature names, counts array
        [features x samples], list of the files read)
    """
    ordered_csv = sorted(glob.glob(os.path.join(glob.escape(str(directory)), "*reads.csv")))
    names, sample_stats, sample_rows = [], [], []
    feature_index = {}
    for file in ordered_csv:
        names.append(Path(file).stem[:-len("_reads")])
        stats, rows = read_sample_file(file)
        sample_stats.append(stats)
        sample_rows.append(rows)
        for feature, _ in rows:
            feature_index.setdefault(feature, len(feature_index))

    counts = np.zeros((len(feature_index), len(names)), dtype=np.int64)
    for column, rows in enumerate(sample_rows):
        for feature, count in rows:
            counts[feature_index[feature], column] += count   # guides sharing a name are summed
    return names, sample_stats, list(feature_index), counts, ordered_csv


def write_counts_table(path, names, feature_names, counts):
    """Write the compiled counts table (one row per feature, one column per sample)."""
    with open(path, "w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["#Feature"] + names)
        for feature, row in zip(feature_names, counts.tolist()):
            writer.writerow([feature] + row)


def compiling(param):
    """
    Combine the per-sample *_reads.csv files into the compiled counts table,
    write the run statistics, and draw the QC figures.
    """
    names, sample_stats, feature_names, counts, ordered_csv = collect_samples(param["directory"])
    run_stats(param, names, sample_stats, counts)
    write_counts_table(os.path.join(param["directory"], f"{param['out_file_name']}.csv"),
                       names, feature_names, counts)

    if param["delete"]:
        for file in ordered_csv:
            os.remove(file)

    colourful_errors("INFO", "Analysis successfully completed")

    print(f"\n{Fore.GREEN} If you find 2FAST2Q useful, please consider citing:{Fore.MAGENTA}\n Bravo AM, Typas A, Veening J. 2022. \n 2FAST2Q: a general-purpose sequence search and counting program for FASTQ files. PeerJ 10:e14041\n DOI: 10.7717/peerj.14041\n{Fore.RESET}")

    if param["test_mode"]:
        colourful_errors("INFO", "Test successful. 2FAST2Q is working as intended!\n")


def csv_writer(path, outfile):
    """ writes the indicated outfile into an .csv file in the directory"""

    with open(path, "w", newline='') as output:
        writer = csv.writer(output)
        writer.writerows(outfile)


def sample_summaries(names, sample_stats):
    """Per-sample read statistics as dicts (name, time, unit and the read counts)."""
    samples = []
    for name, stats in zip(names, sample_stats):
        stats = stats or {}
        samples.append({
            "name": name,
            "time": stats.get("time", ""),
            "unit": stats.get("unit", ""),
            **{key: int(stats.get(key, 0)) for key in
               ("reads", "aligned", "perfect", "mismatch", "not_aligned", "quality_failed", "not_found")},
        })
    return samples


def run_stats(param, names, sample_stats, counts):
    """Write <name>_stats.csv (run parameters + one row per sample), the QC figures and the MultiQC files."""
    from .plots import library_metrics, make_plots

    samples = sample_summaries(names, sample_stats)
    prefix = os.path.join(param["directory"], param["out_file_name"])
    metrics = make_plots(samples, counts, prefix) if names else library_metrics(counts)

    rows = [[line] for line in run_parameters(param)] + [STATS_COLUMNS]
    for sample, metric in zip(samples, metrics):
        rows.append([sample["name"], sample["time"], sample["unit"], sample["reads"], sample["aligned"],
                     sample["perfect"], sample["mismatch"], sample["not_aligned"], sample["quality_failed"],
                     sample["not_found"], metric["zero_features"], f"{metric['gini']:.4f}", f"{metric['median_reads']:g}"])
    csv_writer(f"{prefix}_stats.csv", rows)
    write_multiqc_files(param["directory"], param["out_file_name"], samples, metrics)


def _finite(value, digits):
    """Rounded value, or None (JSON null) when it is undefined, e.g. a sample without reads."""
    return round(value, digits) if np.isfinite(value) else None


def _percent(part, whole):
    return round(100 * part / whole, 2) if whole else 0.0


def write_multiqc_files(directory, out_file_name, samples, metrics):
    """
    Write MultiQC custom-content files (multiqc/<name>_*_mqc.json): per-sample columns
    for the General Statistics table, a read-fate bar chart and a library QC table.
    Running `multiqc` on a folder containing 2FAST2Q output picks them up automatically.
    """
    if not samples:
        return
    folder = os.path.join(directory, "multiqc")
    os.makedirs(folder, exist_ok=True)
    about = "Counts from <a href='https://github.com/afombravo/2FAST2Q'>2FAST2Q</a>."
    general = {sample["name"]: {
        "reads": sample["reads"],
        "aligned": _percent(sample["aligned"], sample["reads"]),
        "mismatch": _percent(sample["mismatch"], sample["reads"]),
        "quality_failed": _percent(sample["quality_failed"], sample["reads"]),
        "not_found": _percent(sample["not_found"], sample["reads"]),
        "gini": _finite(metric["gini"], 3),
    } for sample, metric in zip(samples, metrics)}
    percent = {"min": 0, "max": 100, "suffix": "%", "format": "{:,.1f}"}
    sections = {
        "general_stats": {
            "id": "fast2q_general_stats",
            "plot_type": "generalstats",
            "pconfig": [
                {"reads": {"title": "Reads", "description": "Reads in the sample (2FAST2Q)",
                           "format": "{:,.0f}", "scale": "Blues"}},
                {"aligned": {"title": "% Aligned", "description": "Reads assigned to a feature (2FAST2Q)",
                             "scale": "RdYlGn", **percent}},
                {"mismatch": {"title": "% Mismatch", "description": "Reads assigned with mismatches (2FAST2Q)",
                              "scale": "Blues", "hidden": True, **percent}},
                {"quality_failed": {"title": "% Failed QC",
                                    "description": "Reads failing the Phred quality filters (2FAST2Q)",
                                    "scale": "OrRd", **percent}},
                {"not_found": {"title": "% Not found",
                               "description": "Reads where the feature was not found: no delimiter, "
                                              "or cut off by the read end (2FAST2Q)",
                               "scale": "OrRd", **percent}},
                {"gini": {"title": "Gini", "description": "Gini index of reads per feature: 0 = even (2FAST2Q)",
                          "min": 0, "max": 1, "scale": "Purples", "format": "{:,.2f}"}},
            ],
            "data": general,
        },
        "fate": {  # MultiQC orders custom sections alphabetically: "fate" comes before "library"
            "id": "fast2q_fate",
            "section_name": "2FAST2Q: read fate",
            "description": about + " Where each sample's reads went.",
            "plot_type": "bargraph",
            "pconfig": {"id": "fast2q_fate_plot", "title": "2FAST2Q: read fate", "ylab": "Reads"},
            "categories": {
                "perfect": {"name": "Aligned, no mismatches", "color": "#1b64be"},
                "mismatch": {"name": "Aligned with mismatches", "color": "#84b9f3"},
                "not_aligned": {"name": "Passed quality, not aligned", "color": "#666666"},
                "quality_failed": {"name": "Failed quality", "color": "#9b9b9b"},
                "not_found": {"name": "Feature not found", "color": "#d0d0d0"},
            },
            "data": {sample["name"]: {key: sample[key] for key in
                                      ("perfect", "mismatch", "not_aligned", "quality_failed", "not_found")}
                     for sample in samples},
        },
        "library": {
            "id": "fast2q_library",
            "section_name": "2FAST2Q: library QC",
            "description": about + " Zero-count features, evenness of reads across features "
                                   "(Gini index: 0 = even, 1 = all reads in one feature) and depth.",
            "plot_type": "table",
            "pconfig": {"id": "fast2q_library_table", "title": "2FAST2Q: library QC"},
            "headers": {
                "zero_features": {"title": "Zero-count features", "format": "{:,.0f}"},
                "zero_percent": {"title": "% Zero-count", "suffix": "%", "format": "{:,.2f}"},
                "gini": {"title": "Gini index", "min": 0, "max": 1, "format": "{:,.3f}"},
                "median_reads": {"title": "Median reads per feature", "format": "{:,.1f}"},
            },
            "data": {sample["name"]: {
                "zero_features": metric["zero_features"],
                "zero_percent": _finite(metric["zero_percent"], 2),
                "gini": _finite(metric["gini"], 4),
                "median_reads": _finite(metric["median_reads"], 1),
            } for sample, metric in zip(samples, metrics)},
        },
    }
    for key, content in sections.items():
        with open(os.path.join(folder, f"{out_file_name}_{key}_mqc.json"), "w") as handle:
            json.dump(content, handle, indent=1)
