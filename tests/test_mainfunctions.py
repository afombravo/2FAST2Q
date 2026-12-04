from fast2q.sequence import _mismatch_count, border_finder, seq2bin
from fast2q.fastq_io import sequence_tinder
from fast2q.matching import binary_converter
import numpy as np
import pytest


def within(sequence_a, sequence_b, mismatch):
    """True when two equal-length sequences differ at no more than `mismatch` positions."""
    a, b = seq2bin(sequence_a), seq2bin(sequence_b)
    return _mismatch_count(a, b, 0, 0, a.size, mismatch) <= mismatch


def test_seq2bin():
    """Encode one base code per byte."""
    codes = seq2bin("GATTACA")

    assert codes.dtype == np.uint8
    assert np.array_equal(codes, np.array([2, 0, 3, 3, 0, 1, 0], dtype=np.uint8))


@pytest.mark.parametrize("invalid_base", ["U", "R", "-", ":"])
def test_seq2bin_rejects_non_acgt_symbols(invalid_base):
    """Reject every symbol outside the supported A/C/G/T/N alphabet."""
    with pytest.raises(ValueError, match="only A, C, G, T, and N are supported"):
        seq2bin(f"AC{invalid_base}GT")


def test_seq2bin_reads_are_lenient():
    """Unexpected characters in reads are encoded as N instead of aborting the run."""
    assert np.array_equal(seq2bin(b"AC.T", strict=False), seq2bin("ACNT"))


def test_seq2bin_accepts_lowercase_bases():
    """Treat lowercase DNA bases as their uppercase equivalents."""
    assert np.array_equal(seq2bin("acgtn"), seq2bin("ACGTN"))


def test_n_is_always_a_mismatch():
    """N mismatches canonical bases and also another N."""
    assert within("ACNT", "ACAT", 1)
    assert not within("ACNT", "ACAT", 0)
    assert not within("ACNT", "ACNT", 0)


def test_mismatch_count_counts_last_base():
    """A difference in the final position is counted."""
    assert within("ACGTACG", "ACGTATG", 1)
    assert not within("ACGTACG", "ACGTATG", 0)


def test_binary_converter_groups_features_into_contiguous_matrices():
    """Group same-shaped features into C-contiguous code matrices for Numba."""
    encoded = binary_converter({"GATTACA": None, "TTTTTTT": None, "AC:GT": None})
    matrix, feature_keys = encoded[(7,)]

    assert matrix.flags.c_contiguous
    assert feature_keys == ("GATTACA", "TTTTTTT")
    assert np.array_equal(matrix[0], seq2bin("GATTACA"))
    assert encoded[(2, 2)][1] == ("AC:GT",)


def test_borderFinder():
    """Find a sequence inside a read while allowing one mismatch."""
    a = seq2bin("GATTACA")
    b = seq2bin("TACTGATTACAGCAC")
    m = 1
    match_location_index = border_finder(a, b, m)

    assert match_location_index == 4


@pytest.mark.parametrize("sequence_length", range(1, 13))
@pytest.mark.parametrize("read_offset", range(4))
def test_border_finder_finds_exact_matches_at_every_offset(sequence_length, read_offset):
    """Find exact matches for a range of sequence lengths and offsets."""
    sequence = ("ACGT" * 3)[:sequence_length]
    read = "T" * read_offset + sequence + "T" * sequence_length

    assert border_finder(seq2bin(sequence), seq2bin(read), 0) == read_offset


def test_sequenceTinder():
    """Extract sequence boundaries and reject low-quality delimiters."""
    read_sequence = "TACTGATTACAGCAC"
    read_sequence_bin = seq2bin(read_sequence)
    read_quality = "AAII$%&#III/(&/".encode("utf-8")

    barcode_search_upstream = "TACT"
    barcode_search_downstream = "GCAC"

    barcode_info = {'upstream': barcode_search_upstream,
                    'downstream': barcode_search_downstream,
                    'upstream_bin': [seq2bin(barcode_search_upstream)],
                    'downstream_bin': [seq2bin(barcode_search_downstream)],
                    'miss_search_up': 1,
                    'miss_search_down': 1,
                    'quality_set_up': set(""),
                    'quality_set_down': set("")
                    }

    start, end = sequence_tinder(read_sequence_bin, read_quality, barcode_info)

    assert start == 4
    assert end == 11

    barcode_info['quality_set_down'] = set("/")
    start, end = sequence_tinder(read_sequence_bin, read_quality, barcode_info)

    assert start is None
    assert end is None

    barcode_info['miss_search_down'] = 2
    start, end = sequence_tinder(read_sequence_bin, read_quality, barcode_info)

    assert start == 4
    assert end == 6


def test_sequenceTinderMultiSearch():
    """Extract two features per read using two upstream/downstream delimiter pairs."""
    read_sequence = "AAAAAACACACACACACACACATTCAGGGGGGCCAAAAATAGAGAGAGAGAGACCGAGAGGGGGTTAGCATCG"
    read_sequence_bin = seq2bin(read_sequence)
    read_quality = ("B" * len(read_sequence)).encode("utf-8")

    barcode_search_upstream1 = "CACACATT"
    barcode_search_downstream1 = "TAGAGAGA"
    barcode_search_upstream2 = "GAGACCGA"
    barcode_search_downstream2 = "TAGCATCG"

    barcode_info = {'upstream': barcode_search_upstream1,
                    'downstream': barcode_search_downstream1,
                    'upstream_bin': [seq2bin(barcode_search_upstream1), seq2bin(barcode_search_upstream2)],
                    'downstream_bin': [seq2bin(barcode_search_downstream1), seq2bin(barcode_search_downstream2)],
                    'miss_search_up': 0,
                    'miss_search_down': 0,
                    'quality_set_up': set(""),
                    'quality_set_down': set("")
                    }

    barcodes = []
    for i in range(2):
        start, end = sequence_tinder(read_sequence_bin, read_quality, barcode_info, i)
        barcodes.append(read_sequence[start:end])

    assert barcodes[0] == "CAGGGGGGCCAAAAA"
    assert barcodes[1] == "GAGGGGGT"


@pytest.mark.parametrize("mismatch", [0, 3, 10])
def test_border_finder_never_aligns_past_the_read_end(mismatch):
    """Every alignment compares the whole sequence: it can never hang off the read."""
    sequence = seq2bin("ACGTAC")
    read = seq2bin("TTTTTACG")  # "ACG" at the end would only match if overhang were allowed
    position = border_finder(sequence, read, mismatch)
    assert position is None or position + sequence.size <= read.size
    assert border_finder(seq2bin("ACGTACGTAC"), seq2bin("ACGTAC"), 10) is None  # longer than the read


# --- Exact delimiter search (bytes.find) must give the same answer as border_finder ---

def _delimiter_param(upstream, downstream, miss_up, miss_down, length=6):
    from fast2q.fastq_io import prepare_extraction
    param = {'upstream': upstream, 'downstream': downstream, 'start': "0", 'length': length,
             'miss_search_up': miss_up, 'miss_search_down': miss_down,
             'quality_set_up': set("#"), 'quality_set_down': set("#")}
    prepare_extraction(param)
    return param


def test_read_encoding_matches_lookup_for_every_byte():
    """The translate-based read encoding gives the lookup-table codes for all 256 byte values."""
    from fast2q.sequence import _READ_CODES, _READ_LOOKUP
    every_byte = bytes(range(256))
    assert np.array_equal(seq2bin(every_byte, strict=False), _READ_LOOKUP[np.frombuffer(every_byte, np.uint8)])
    assert every_byte.translate(_READ_CODES) == seq2bin(every_byte, strict=False).tobytes()


def test_exact_delimiters_are_only_those_without_mismatches_or_n():
    """Delimiters with N or allowed mismatches keep the mismatch-aware search."""
    param = _delimiter_param("CACCG,ACNGT", "gtttt,GTAC", 0, 1)
    upstream = [search[0] for search in param['delimiter_searches']]
    downstream = [search[1] for search in param['delimiter_searches']]
    assert [search[1] for search in upstream] == [seq2bin("CACCG").tobytes(), None]
    assert [search[1] for search in downstream] == [None, None]
    assert all(search[3] == b"#" for search in upstream + downstream)


def _random_reads(upstream, downstream, count=3000):
    """Random reads with N, lowercase and odd characters, most holding (possibly damaged) delimiters."""
    rng = np.random.default_rng(7)
    alphabet = np.frombuffer(b"ACGTACGTACGTNacgtn.X", np.uint8)
    delimiters = [d.encode() for side in (upstream, downstream) if side for d in side.split(",")]
    for _ in range(count):
        read = bytearray(rng.choice(alphabet, size=int(rng.integers(0, 40))).tobytes())
        for delimiter in delimiters:
            if len(delimiter) <= len(read) and rng.random() < 0.7:
                copy = bytearray(delimiter.lower() if rng.random() < 0.2 else delimiter)
                if rng.random() < 0.4:
                    copy[int(rng.integers(len(copy)))] = alphabet[int(rng.integers(alphabet.size))]
                at = int(rng.integers(len(read) - len(copy) + 1))
                read[at:at + len(copy)] = copy
        yield bytes(read), rng.choice(np.frombuffer(b"#IIIIIIIII", np.uint8), size=len(read)).tobytes()


DELIMITER_CASES = [("ACG", "TTA"), ("CACCG", "GTTTT"), ("ACNG", "TA"), (None, "GTA"), ("CGT", None), ("AC,GG", "TT,CA")]


@pytest.mark.parametrize("miss_up,miss_down", [(0, 0), (0, 1), (1, 0), (2, 2)])
@pytest.mark.parametrize("upstream,downstream", DELIMITER_CASES)
def test_exact_delimiter_search_matches_border_finder(upstream, downstream, miss_up, miss_down):
    """The prepared search (bytes.find for exact delimiters) finds the same features as the eight keys alone."""
    from fast2q.fastq_io import locate_feature
    from fast2q.sequence import _READ_CODES
    param = _delimiter_param(upstream, downstream, miss_up, miss_down, length=4)
    reference = {key: value for key, value in param.items() if key != "delimiter_searches"}  # the eight-key path
    for read, quality in _random_reads(upstream, downstream):
        read_bin = seq2bin(read, strict=False)
        for i in range(param['search_iterations']):
            expected = locate_feature(read_bin, quality, reference, i)
            assert locate_feature(read_bin, quality, param, i, read.translate(_READ_CODES)) == expected, read
            assert locate_feature(read_bin, quality, param, i) == expected, read


@pytest.mark.parametrize("miss_up,miss_down", [(0, 0), (0, 1), (1, 0), (2, 2)])
@pytest.mark.parametrize("upstream,downstream", DELIMITER_CASES[:5])
def test_read_loop_extracts_what_locate_feature_finds(upstream, downstream, miss_up, miss_down):
    """The read loop (read codes from bytes.translate, a NumPy array only when needed) counts what locate_feature finds."""
    from fast2q.fastq_io import NOT_FOUND, fastq_parser, locate_feature
    param = _delimiter_param(upstream, downstream, miss_up, miss_down, length=4)
    param.update({'Running Mode': 'EC', 'miss': 0, 'quality_set': set("#")})
    reference = {key: value for key, value in param.items() if key != "delimiter_searches"}
    lines, expected = [], {"reads": 0, "not_found": 0, "quality_failed": 0, "perfect_counter": 0}
    counts = {}
    for read, quality in _random_reads(upstream, downstream):
        lines += [b"@r", read, b"+", quality]
        expected["reads"] += 1
        start, end, problem = locate_feature(seq2bin(read, strict=False), quality, reference)
        if problem is not None:
            expected["not_found" if problem is NOT_FOUND else "quality_failed"] += 1
        elif end > len(read) or end == start:
            expected["not_found"] += 1
        elif b"#" in quality[start:end]:
            expected["quality_failed"] += 1
        else:
            expected["perfect_counter"] += 1
            feature = read[start:end].upper().decode()
            counts[feature] = counts.get(feature, 0) + 1
    features = {}
    _, _, stats = fastq_parser(lines, features, {"failed_reads": set(), "passed_reads": {}}, False, param, None)
    assert {key: stats[key] for key in expected} == expected
    assert {key: feature.counts for key, feature in features.items()} == counts
