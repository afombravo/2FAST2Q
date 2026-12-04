"""DNA sequence encoding and Hamming-distance kernels.

Bases are stored one per byte: A=0, C=1, G=2, T=3, N=4. An N never matches
anything (not even another N), so it always counts as a mismatch.
"""
import numpy as np
from numba import njit

N_CODE = 4
_INVALID_CODE = 255

# Lookup from ASCII byte to base code; upper and lower case are accepted.
_BASE_LOOKUP = np.full(256, _INVALID_CODE, dtype=np.uint8)
for _code, _bases in enumerate(("Aa", "Cc", "Gg", "Tt", "Nn")):
    for _base in _bases:
        _BASE_LOOKUP[ord(_base)] = _code
# Reads are encoded leniently: any unexpected character behaves like N (a mismatch).
_READ_LOOKUP = np.where(_BASE_LOOKUP == _INVALID_CODE, N_CODE, _BASE_LOOKUP).astype(np.uint8)
# The same rule as a bytes.translate table (C speed, one pass over the read): byte -> base code
_READ_CODES = bytes(_READ_LOOKUP.tolist())


def cached_njit(func):
    """
    numba.njit with the compiled code cached on disk, so later runs start faster.

    Without a writable cache folder (e.g. a read-only install in a container run as
    another user), numba refuses cache=True; the function is then compiled every run.
    """
    try:
        return njit(cache=True)(func)
    except RuntimeError:
        return njit(func)


def seq2bin(sequence, strict=True):
    """
    Encode a nucleotide sequence as a uint8 array of base codes.

    Parameters
    ----------
    sequence : str or bytes
        Nucleotide sequence. Lowercase bases are accepted.
    strict : bool, optional
        If True (default, used for guides and delimiters), reject characters
        other than A/C/G/T/N. If False (used for reads), encode them as N.

    Returns
    -------
    numpy.ndarray
        uint8 base codes (A=0, C=1, G=2, T=3, N=4).

    Raises
    ------
    ValueError
        If strict and the input contains a character other than A, C, G, T, or N.
    """
    if isinstance(sequence, str):
        raw = sequence.encode("ascii", errors="replace")
    elif isinstance(sequence, (bytes, bytearray)):
        raw = sequence
    else:
        raise TypeError("sequence must be a string or bytes")

    if not strict:
        # bytearray: the array stays writable
        return np.frombuffer(bytearray(raw.translate(_READ_CODES)), dtype=np.uint8)
    codes = _BASE_LOOKUP[np.frombuffer(raw, dtype=np.uint8)]
    if codes.size and codes.max() == _INVALID_CODE:
        invalid_index = int(np.argmax(codes == _INVALID_CODE))
        raise ValueError(
            f"Unsupported nucleotide {chr(raw[invalid_index])!r} at index "
            f"{invalid_index}; only A, C, G, T, and N are supported."
        )
    return codes


def _encode_feature_segments(sequence, strict=True):
    """Encode ':'-separated components and return (codes, component lengths)."""
    components = sequence.split(":")
    if strict and not all(components):
        raise ValueError("Feature components separated by ':' cannot be empty")
    return seq2bin("".join(components), strict), tuple(len(component) for component in components)


@cached_njit
def _mismatch_count(codes1, codes2, offset1, offset2, length, mismatch_limit):
    """Count mismatching (or N) positions, stopping once above the limit."""
    mismatches = 0
    for index in range(length):
        base = codes1[offset1 + index]
        if base != codes2[offset2 + index] or base == N_CODE:
            mismatches += 1
            if mismatches > mismatch_limit:
                return mismatches
    return mismatches


@cached_njit
def border_finder(seq, read, mismatch, start_place=0):
    """
    Find the first position where a sequence matches a read within a mismatch threshold.

    Parameters
    ----------
    seq, read : numpy.ndarray
        Base codes from seq2bin.
    mismatch : int
        Maximum number of mismatches allowed.
    start_place : int, optional
        Start index for the search (default is 0).

    Returns
    -------
    int or None
        Index position where the sequence is found, or None if not found.
    """
    if seq.size > read.size or start_place < 0:
        return None
    for position in range(start_place, read.size - seq.size + 1):
        if _mismatch_count(seq, read, 0, position, seq.size, mismatch) <= mismatch:
            return position
    return None
