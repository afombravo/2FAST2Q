"""Input path discovery and guide-file loading."""
import glob
import os
from dataclasses import dataclass
from pathlib import Path

from .errors import Fast2QError
from .reporting import colourful_errors
from .sequence import _encode_feature_segments


@dataclass
class Features:
    """
    Data class for storing feature information and read counts.

    Attributes
    ----------
    name : str
        The name of the feature (e.g., guide RNA or sequence identifier).
    counts : int
        The count of reads associated with this feature.

    Usage
    -----
    Each feature instance represents a unique sequence, with its associated read
    counts stored for tracking occurrences.
    """

    name: str
    counts: int


def path_finder(folder_path, extension):
    """
    Find files with a given extension in a directory and retrieve their sizes.

    Parameters
    ----------
    folder_path : str
        Path to the folder where files should be searched.
    extension : list of str
        List of file extensions (e.g., ["*.csv", "*.txt"]) to search for.

    Returns
    -------
    list of list
        A list where each entry is [file_path, file_size].
    """
    pathing = []
    for exten in extension:
        for filename in glob.glob(os.path.join(glob.escape(str(folder_path)), exten)):  # e.g. "run [1]" is a name
            pathing.append([filename] + [os.path.getsize(filename)])
    return pathing


def path_parser(folder_path, extension):
    """
    Retrieve [path, size] entries sorted by file size (smallest first).

    Parameters
    ----------
    folder_path : str
        Path to the folder where files should be searched.
    extension : list of str
        List of file extensions (e.g., ["*.csv", "*.txt"]) to search for.

    Returns
    -------
    list of list
        [file_path, file_size] entries sorted by size.

    Raises
    ------
    Fast2QError
        If no files matching the given extension are found.
    """
    ordered = sorted(path_finder(folder_path, extension), key=lambda entry: entry[1])
    if not ordered:
        kinds = " or ".join(pattern.lstrip("*") for pattern in extension)
        raise Fast2QError(f"No {kinds} files found in {folder_path}. Check the path.")
    return ordered


def _read_text(path):
    """Text of a CSV saved as UTF-8 (with or without BOM) or, failing that, a Windows/Latin-1 file."""
    raw = Path(path).read_bytes()
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        return raw.decode("cp1252", errors="replace")


def features_loader(guides):
    """
    Load feature names and sequences from a CSV file (comma, semicolon or tab separated).

    A header line, blank lines and empty spreadsheet rows (e.g. ",,") are skipped.

    Returns
    -------
    dict
        {sequence: Features(name, 0)}

    Raises
    ------
    Fast2QError
        If the file is missing, not separated by , ; or tab, or contains an invalid sequence.
    """
    colourful_errors("INFO", "Loading Features")

    if not os.path.isfile(guides):
        raise Fast2QError(f"Check the path to the features file. No .csv file found in the following path: {guides}")

    rows = list(enumerate(_read_text(guides).splitlines(), start=1))
    rows = [(number, line) for number, line in rows if line.strip()]

    separator = next(
        (sep for sep in (",", ";", "\t") if rows and all(sep in line for _, line in rows)),
        None,
    )
    if separator is None:
        raise Fast2QError("The given .csv file doesn't seem to be comma, semicolon, or tab separated. "
                          "Please double check that the file's column separation.")

    entries = []
    for row_index, (number, line) in enumerate(rows):
        fields = line.split(separator)
        entries.append((fields[0], fields[1], f"line {number} of {guides}", row_index == 0 and line))
    features = features_from_pairs(entries)
    colourful_errors("INFO", f"{len(features)} different features were provided.")
    return features


def features_from_pairs(entries):
    """
    Build {sequence: Features(name, 0)} from (name, sequence, where, header_line) entries.

    Sequences are upper-cased and spaces removed; empty sequences are skipped. An invalid
    sequence raises Fast2QError, unless the entry carries its line as `header_line`
    (the first line of a file), which is then skipped as a header. Repeated names or
    sequences produce warnings; only the first entry of a repeated sequence is kept.
    """
    features, names = {}, set()
    for name, sequence, where, header_line in entries:
        name = str(name).strip()
        sequence = str(sequence).replace(" ", "").upper()
        if not sequence:
            continue  # empty spreadsheet row such as ",,"

        try:
            _encode_feature_segments(sequence)
        except ValueError as error:
            if header_line:
                colourful_errors("INFO", f"Skipping header line: {header_line}")
                continue
            raise Fast2QError(f"Invalid feature sequence ({where}): {error}") from error

        if name in names:
            colourful_errors("WARNING", f"The name {name} seems to appear at least twice. This MIGHT result in unexpected behaviour. Please have only unique name entries in your features.csv file.")

        if sequence not in features:
            features[sequence] = Features(name, 0)
            names.add(name)
        else:
            colourful_errors("WARNING", f"{features[sequence].name} and {name} share the same sequence. Only {features[sequence].name} will be considered valid. {name} will be ignored.")

    if not features:
        raise Fast2QError("No valid features were found.")
    return features


def extraction_positions(param):
    """Number of features extracted per read (fixed start positions or delimiter pairs)."""
    if param['upstream'] is None and param['downstream'] is None:
        return len(str(param['start']).split(","))
    return max(len(param[key].split(",")) for key in ("upstream", "downstream") if param[key] is not None)


def _examples(names):
    return ", ".join(names[:5]) + (", ..." if len(names) > 5 else "")


def warn_unmatchable_guides(features, positions, mismatches=None):
    """
    Warn about guides that can never be counted: guides need one ':' component per
    extracted feature, or a single component (standalone guides, used as a fallback
    for multi-feature reads that match no full guide). With `mismatches` given, also
    warn about guides with more N than allowed mismatches (an N always mismatches).
    """
    unmatchable = [feature.name for sequence, feature in features.items()
                   if sequence.count(":") + 1 not in (1, positions)]
    if unmatchable:
        colourful_errors("WARNING", f"{len(unmatchable)} feature(s) have neither {positions} ':'-separated "
                         f"components (one per extracted position) nor a single one, and can never be counted: "
                         f"{_examples(unmatchable)}")
    if mismatches is not None:
        too_many_n = [feature.name for sequence, feature in features.items() if sequence.count("N") > mismatches]
        if too_many_n:
            colourful_errors("WARNING", f"{len(too_many_n)} feature(s) contain more N than the allowed mismatches "
                             f"(--mismatches {mismatches}; an N always counts as a mismatch) and can never be counted: "
                             f"{_examples(too_many_n)}")
