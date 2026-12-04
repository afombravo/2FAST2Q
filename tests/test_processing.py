import csv
import gzip
import os
import pytest

from fast2q.fastq_io import reads_counter
from fast2q.inputs import Features, features_loader
from fast2q.matching import configure_feature_lengths
from fast2q.reporting import compiling


def write_fastq(path, records):
    with path.open("w", encoding="ascii", newline="") as fastq:
        for name, sequence, quality in records:
            fastq.write(f"@{name}\n{sequence}\n+\n{quality}\n")


def counter_parameters(**overrides):
    parameters = {
        "miss": 1,
        "start": "0",
        "length": 4,
        "upstream": None,
        "downstream": None,
        "Progress bar": False,
        "big_file_split": False,
        "Running Mode": "C",
        "quality_set": {"!"},
        "miss_search_up": 0,
        "miss_search_down": 0,
        "quality_set_up": set(),
        "quality_set_down": set(),
    }
    parameters.update(overrides)
    return parameters


def test_features_loader_strips_spaces_from_sequences(tmp_path):
    """Ignore whitespace around a feature sequence while loading its CSV row."""
    feature_file = tmp_path / "features.csv"
    feature_file.write_text("guide1, ACGT \n", encoding="ascii")

    features = features_loader(str(feature_file))

    assert list(features) == ["ACGT"]
    assert features["ACGT"] == Features(name="guide1", counts=0)


@pytest.mark.parametrize("separator", [",", ";", "\t"])
def test_features_loader_skips_header_and_empty_rows(tmp_path, separator):
    """Skip a header line, blank lines and empty spreadsheet rows anywhere in the file."""
    feature_file = tmp_path / "features.csv"
    rows = ["name{0}sequence", "g1{0}ACGT", "", "{0}", "g2{0}TTGA", "{0}{0}"]
    feature_file.write_text("\n".join(row.format(separator) for row in rows) + "\n", encoding="ascii")

    features = features_loader(str(feature_file))

    assert list(features) == ["ACGT", "TTGA"]


def test_features_loader_exits_cleanly_on_invalid_sequence(tmp_path):
    """Report an invalid sequence after the first line as a fatal error, not a traceback."""
    feature_file = tmp_path / "features.csv"
    feature_file.write_text("g1,ACGT\ng2,ACXT\n", encoding="ascii")

    from fast2q.errors import Fast2QError

    with pytest.raises(Fast2QError, match="line 2"):
        features_loader(str(feature_file))


def test_counter_infers_maximum_guide_length_per_component(tmp_path):
    """Use each guide position's longest reference component as its extraction span."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("variable_lengths", "AAAAACCCCCC", "I" * 11)])
    features = {
        "AAAA:CCCCCC": Features(name="mixed_length_guide", counts=0),
        "GGGGG:TTTT": Features(name="other_guide", counts=0),
    }
    parameters = configure_feature_lengths(
        counter_parameters(start="0,5", length=None), features
    )

    assert parameters["component_lengths"] == (5, 6)
    assert parameters["length"] == 6

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        parameters,
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert counted_features["AAAA:CCCCCC"].counts == 1
    assert sample_stats["perfect_counter"] == 1


def test_counter_keeps_an_explicit_length_override():
    """Preserve the previous fixed extraction length when users supply one."""
    parameters = configure_feature_lengths(
        counter_parameters(length=7), {"AAAA:CCCCCC": Features("guide", 0)}
    )

    assert parameters["length"] == 7
    assert parameters["component_lengths"] is None


def test_reads_counter_counts_perfect_mismatch_unmatched_and_low_quality_reads(tmp_path):
    """Classify reads correctly across exact, mismatched, unmatched, and filtered cases."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(
        fastq,
        [
            ("perfect", "ACGT", "IIII"),
            ("one_mismatch", "ACGA", "IIII"),
            ("unmatched", "TTAA", "IIII"),
            ("low_quality", "ACGT", "!III"),
        ],
    )
    features = {"ACGT": Features(name="guide1", counts=0)}
    reads_stats = {"failed_reads": set(), "passed_reads": {}}

    counted_features, _, sample_stats = reads_counter(
        0, str(fastq), features, counter_parameters(), reads_stats
    )

    assert counted_features["ACGT"].counts == 2
    assert sample_stats == {
        "reads": 4,
        "perfect_counter": 1,
        "imperfect_counter": 1,
        "non_aligned_counter": 1,
        "quality_failed": 1,
        "not_found": 0,
    }


def test_reads_counter_rejects_ambiguous_mismatch_assignments(tmp_path):
    """Do not assign a read when it is within the mismatch limit of two features."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("ambiguous", "AAAG", "IIII")])
    features = {
        "AAAA": Features(name="guide1", counts=0),
        "AAAT": Features(name="guide2", counts=0),
    }

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        counter_parameters(length=4),
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert {feature.counts for feature in counted_features.values()} == {0}
    assert sample_stats["imperfect_counter"] == 0
    assert sample_stats["non_aligned_counter"] == 1


def test_reads_counter_counts_n_as_a_mismatch(tmp_path):
    """Assign a read containing N when the mismatch allowance permits it."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("ambiguous_base", "ACNT", "IIII")])
    features = {"ACGT": Features(name="guide", counts=0)}

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        counter_parameters(length=4, miss=1),
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert counted_features["ACGT"].counts == 1
    assert sample_stats["imperfect_counter"] == 1


def test_reads_counter_prefers_longest_guide_contained_in_extracted_sequence(tmp_path):
    """Resolve nested exact guide matches by choosing the longest contained guide."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("nested_guides", "ATACCGT", "I" * 7)])
    features = {
        "ACC": Features(name="short_guide", counts=0),
        "TACCGT": Features(name="long_guide", counts=0),
    }

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        counter_parameters(length=7, miss=0),
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert counted_features["TACCGT"].counts == 1
    assert counted_features["ACC"].counts == 0
    assert sample_stats["perfect_counter"] == 1


def test_reads_counter_seed_search_matches_shorter_guide_with_mismatch(tmp_path):
    """Find a shorter guide inside a read and verify its Hamming mismatch count."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("contained_mismatch", "TAACATA", "I" * 7)])
    features = {"AACGT": Features(name="guide", counts=0)}

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        counter_parameters(length=7, miss=1),
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert counted_features["AACGT"].counts == 1
    assert sample_stats["imperfect_counter"] == 1


def test_reads_counter_does_not_resolve_an_exact_tie_with_a_mismatch_match(tmp_path):
    """Keep an exact equal-length ambiguity from being overridden at a looser tier."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("ambiguous_exact", "ATACCGT", "I" * 7)])
    features = {
        "ACC": Features(name="short_guide_a", counts=0),
        "CCG": Features(name="short_guide_b", counts=0),
        # This longer guide is one mismatch away, but the exact short matches tie.
        "TACCAT": Features(name="long_guide", counts=0),
    }

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        counter_parameters(length=7, miss=1),
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert {feature.counts for feature in counted_features.values()} == {0}
    assert sample_stats["perfect_counter"] == 0
    assert sample_stats["imperfect_counter"] == 0
    assert sample_stats["non_aligned_counter"] == 1


def test_reads_counter_extract_and_count_counts_observed_sequences(tmp_path):
    """Count repeated extracted sequences and exclude a low-quality read."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(
        fastq,
        [
            ("first", "ACGT", "IIII"),
            ("repeat", "ACGT", "IIII"),
            ("low_quality", "TTAA", "!III"),
        ],
    )

    extracted, _, sample_stats = reads_counter(
        0,
        str(fastq),
        {},
        counter_parameters(miss=0, **{"Running Mode": "EC"}),
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert extracted["ACGT"].counts == 2
    assert sample_stats["reads"] == 3
    assert sample_stats["perfect_counter"] == 2
    assert sample_stats["quality_failed"] == 1


@pytest.mark.parametrize(
    ("sequence", "upstream", "downstream"),
    [
        ("AAAACCCC", "AAAA", None),
        ("CCCCGGGG", None, "GGGG"),
    ],
)
def test_reads_counter_extracts_with_one_delimiter(
    tmp_path, sequence, upstream, downstream
):
    """Extract a fixed-length feature using either an upstream or downstream anchor."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("anchored", sequence, "I" * len(sequence))])
    parameters = counter_parameters(
        miss=0,
        upstream=upstream,
        downstream=downstream,
        **{"Running Mode": "EC"},
    )

    extracted, _, sample_stats = reads_counter(
        0,
        str(fastq),
        {},
        parameters,
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert extracted["CCCC"].counts == 1
    assert sample_stats["perfect_counter"] == 1


def test_reads_counter_assigns_two_features_from_fixed_positions(tmp_path):
    """Join fixed-position features in read order and assign each combined feature."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(
        fastq,
        [
            ("first_pair", "AAAACCCC", "IIIIIIII"),
            ("second_pair", "GGGGTTTA", "IIIIIIII"),
        ],
    )
    features = {
        "AAAA:CCCC": Features(name="pair1", counts=0),
        "GGGG:TTTT": Features(name="pair2", counts=0),
    }

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        counter_parameters(start="0,4", length=4, miss=1),
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert {key: value.counts for key, value in counted_features.items()} == {
        "AAAA:CCCC": 1,
        "GGGG:TTTT": 1,
    }
    assert sample_stats["perfect_counter"] == 1
    assert sample_stats["imperfect_counter"] == 1


def test_reads_counter_assigns_two_features_from_paired_searches(tmp_path):
    """Extract multiple paired search regions and assign their combined feature."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("two_regions", "AAAACCCCGGGGTTTTAAAA", "I" * 20)])
    features = {"CCCC:TTTT": Features(name="pair", counts=0)}
    parameters = counter_parameters(
        miss=0,
        upstream="AAAA,GGGG",
        downstream="GGGG,AAAA",
    )

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        parameters,
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert counted_features["CCCC:TTTT"].counts == 1
    assert sample_stats["perfect_counter"] == 1


def test_reads_counter_matches_variable_length_components_without_crossing_boundary(
    tmp_path,
):
    """Match contained guide components independently across paired delimiters."""
    fastq = tmp_path / "sample.fastq"
    sequence = "AAAATAACGGGGGTTCCCC"
    write_fastq(fastq, [("variable_components", sequence, "I" * len(sequence))])
    features = {
        "AAC:TT": Features(name="long_component_match", counts=0),
        "A:TT": Features(name="short_component_match", counts=0),
        # ACG occurs only across the extracted component boundary if flattened.
        "ACG:TT": Features(name="boundary_crossing_trap", counts=0),
    }
    parameters = counter_parameters(
        miss=0,
        upstream="AAAA,GGGG",
        downstream="GGGG,CCCC",
    )

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        parameters,
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert counted_features["AAC:TT"].counts == 1
    assert counted_features["A:TT"].counts == 0
    assert counted_features["ACG:TT"].counts == 0
    assert sample_stats["perfect_counter"] == 1


def test_reads_counter_allows_mismatches_in_delimiters(tmp_path):
    """Find and assign a feature when both delimiters contain an allowed mismatch."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("mismatched_anchors", "AAATCCCCGATC", "I" * 12)])
    features = {"CCCC": Features(name="guide", counts=0)}
    parameters = counter_parameters(
        miss=0,
        upstream="AAAA",
        downstream="GATT",
        miss_search_up=1,
        miss_search_down=1,
    )

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        parameters,
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert counted_features["CCCC"].counts == 1
    assert sample_stats["perfect_counter"] == 1


@pytest.mark.parametrize("low_quality_anchor", [0, 8])
def test_reads_counter_rejects_low_quality_search_delimiters(
    tmp_path, low_quality_anchor
):
    """Reject reads when either delimiter has a base below its quality threshold."""
    fastq = tmp_path / "sample.fastq"
    quality = list("I" * 12)
    quality[low_quality_anchor] = "!"
    write_fastq(fastq, [("low_quality_anchor", "AAAACCCCGGGG", "".join(quality))])
    features = {"CCCC": Features(name="guide", counts=0)}
    parameters = counter_parameters(
        miss=0,
        upstream="AAAA",
        downstream="GGGG",
        quality_set_up={"!"},
        quality_set_down={"!"},
    )

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        parameters,
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert counted_features["CCCC"].counts == 0
    assert sample_stats["quality_failed"] == 1


def test_reads_counter_extracts_between_delimiters_from_gzip_fastq(tmp_path):
    """Read compressed FASTQ input and extract the bases between delimiters."""
    fastq = tmp_path / "sample.fastq.gz"
    with gzip.open(fastq, "wt", encoding="ascii", newline="") as compressed_fastq:
        compressed_fastq.write("@read1\nAAAACCCCGGGG\n+\nIIIIIIIIIIII\n")
    parameters = counter_parameters(
        miss=0,
        upstream="AAAA",
        downstream="GGGG",
        **{"Running Mode": "EC"},
    )

    extracted, _, sample_stats = reads_counter(
        0,
        str(fastq),
        {},
        parameters,
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert extracted["CCCC"].counts == 1
    assert sample_stats["reads"] == 1
    assert sample_stats["perfect_counter"] == 1


def test_reads_counter_uses_isal_gzip_reader(tmp_path):
    """Read and count gzip FASTQ input through the required ISA-L reader."""
    fastq = tmp_path / "sample.fastq.gz"
    with gzip.open(fastq, "wt", encoding="ascii", newline="") as compressed_fastq:
        compressed_fastq.write("@read1\nACGT\n+\nIIII\n")
    features = {"ACGT": Features(name="guide", counts=0)}

    counted_features, _, sample_stats = reads_counter(
        0,
        str(fastq),
        features,
        counter_parameters(miss=0),
        {"failed_reads": set(), "passed_reads": {}},
    )

    assert counted_features["ACGT"].counts == 1
    assert sample_stats["perfect_counter"] == 1


def test_compiling_combines_sample_counts_and_fills_missing_features(tmp_path, monkeypatch):
    """Merge per-sample counts and fill absent features with zeroes."""
    sample_a = tmp_path / "sample_a_reads.csv"
    sample_a.write_text(
        "#sample stats\n#Feature,Reads\nguide1,4\nguide2,0\n", encoding="utf-8"
    )
    sample_b = tmp_path / "sample_b_reads.csv"
    sample_b.write_text(
        "#sample stats\n#Feature,Reads\nguide2,2\nguide3,1\n", encoding="utf-8"
    )
    monkeypatch.setattr("fast2q.reporting.run_stats", lambda *args: None)
    parameters = {
        "directory": str(tmp_path),
        "version": "test",
        "miss": 1,
        "phred": 30,
        "length": 4,
        "start": "0",
        "Running Mode": "C",
        "upstream": None,
        "downstream": None,
        "miss_search_up": 0,
        "miss_search_down": 0,
        "qual_up": 30,
        "qual_down": 30,
        "out_file_name": "compiled",
        "delete": False,
        "test_mode": False,
    }

    compiling(parameters)

    with (tmp_path / "compiled.csv").open(encoding="utf-8", newline="") as result_file:
        rows = list(csv.reader(result_file))
    assert rows[0] == ["#Feature", "sample_a", "sample_b"]
    assert {row[0]: row[1:] for row in rows[1:]} == {
        "guide1": ["4", "0"],
        "guide2": ["0", "2"],
        "guide3": ["0", "1"],
    }


@pytest.mark.parametrize("block_size", [1, 7, 64, 1000, 10**6])
@pytest.mark.parametrize("trailing_newline", [True, False])
def test_fastq_blocks_only_yield_whole_records(block_size, trailing_newline):
    """Blocks re-join to the original stream and never cut a 4-line record."""
    import io
    from fast2q.fastq_io import _fastq_blocks

    text = "".join(f"@r{i}\n{'ACGT' * (i % 5 + 1)}\n+\n{'I' * 4 * (i % 5 + 1)}\n" for i in range(50))
    if not trailing_newline:
        text = text[:-1]
    blocks = list(_fastq_blocks(io.BytesIO(text.encode()), block_size))

    assert b"".join(blocks) == text.encode()
    for block in blocks[:-1]:
        assert block.count(b"\n") % 4 == 0 and block.endswith(b"\n")


@pytest.mark.parametrize("mode", ["C", "EC"])
def test_file_split_mode_matches_single_process(tmp_path, mode):
    """Splitting one file across worker processes gives the same counts as one process."""
    import random
    from fast2q import fastq_io

    rng = random.Random(1)
    guides = ["".join(rng.choice("ACGT") for _ in range(8)) for _ in range(20)]
    records = []
    for index in range(3000):
        sequence = list(rng.choice(guides) + "".join(rng.choice("ACGT") for _ in range(4)))
        if index % 3 == 0:
            sequence[rng.randrange(8)] = rng.choice("ACGTN")
        quality = "".join(rng.choice("#I") if index % 7 == 0 else "I" for _ in sequence)
        records.append((f"r{index}", "".join(sequence), quality))
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, records)

    def run(split):
        features = {guide: Features(name=f"g{n}", counts=0) for n, guide in enumerate(guides)}
        parameters = counter_parameters(length=8, miss=1, big_file_split=split, cpu=2,
                                        **{"Running Mode": mode})
        parameters["sequencing_files"] = {"len_files": 1}
        counted, _, stats = fastq_io.reads_counter(
            0, str(fastq), features if mode == "C" else {}, parameters,
            {"failed_reads": set(), "passed_reads": {}})
        return {sequence: feature.counts for sequence, feature in counted.items()}, stats

    original_block_size = fastq_io.SPLIT_BLOCK_BYTES
    single = run(split=False)
    try:
        fastq_io.SPLIT_BLOCK_BYTES = 4096  # force many blocks
        split = run(split=True)
    finally:
        fastq_io.SPLIT_BLOCK_BYTES = original_block_size

    assert split == single
    assert single[1]["reads"] == 3000


@pytest.mark.parametrize("damage", ["truncated", "corrupted"])
def test_damaged_gzip_warns_and_keeps_partial_counts_in_both_modes(tmp_path, damage):
    """A truncated or corrupted .gz is processed up to the damage, warns instead of crashing,
    and whole-file and file-split mode keep nearly the same reads."""
    import gzip as gzip_module
    import random
    import warnings
    from fast2q import fastq_io
    from fast2q.errors import Fast2QWarning
    from fast2q.reporting import set_quiet

    rng = random.Random(2)
    text = "".join(
        f"@r{n}\n{''.join(rng.choice('ACGT') for _ in range(30))}\n+\n{'I' * 30}\n" for n in range(20000)
    )
    compressed = bytearray(gzip_module.compress(text.encode()))
    if damage == "truncated":
        compressed = compressed[: len(compressed) // 2]
    else:
        middle = len(compressed) // 2
        compressed[middle:middle + 64] = bytes(64)
    fastq = tmp_path / "sample.fastq.gz"
    fastq.write_bytes(bytes(compressed))

    def run(split):
        parameters = counter_parameters(length=8, miss=0, big_file_split=split, cpu=2,
                                        **{"Running Mode": "EC"})
        parameters["sequencing_files"] = {"len_files": 1}
        set_quiet(True)
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                _, _, stats = fastq_io.reads_counter(0, str(fastq), {}, parameters,
                                                     {"failed_reads": set(), "passed_reads": {}})
        finally:
            set_quiet(False)
        assert any(issubclass(w.category, Fast2QWarning) and "corrupted gzip" in str(w.message)
                   for w in caught)
        return stats

    original_block_size = fastq_io.SPLIT_BLOCK_BYTES
    single = run(split=False)
    try:
        fastq_io.SPLIT_BLOCK_BYTES = 4096  # force many blocks
        split = run(split=True)
    finally:
        fastq_io.SPLIT_BLOCK_BYTES = original_block_size

    assert 0 < single["reads"] <= 20000
    if damage == "truncated":
        assert single["reads"] < 20000
    # The decompressor drops what it was decoding when the damage is hit, at most one read
    # (SPLIT_READ_BYTES) in file-split mode: the two modes differ by at most that many reads.
    record_bytes = len(text) // 20000
    assert 0 <= single["reads"] - split["reads"] <= fastq_io.SPLIT_READ_BYTES // record_bytes


def test_fastq_blocks_yield_whole_records_read_before_an_error():
    """On a read error, every whole record read so far is yielded before the error is re-raised."""
    import io
    from fast2q.fastq_io import _fastq_blocks

    records = [b"@r%d\nACGT\n+\nIIII\n" % n for n in range(100)]

    class FailingStream(io.BytesIO):
        """Delivers 300 bytes per read, then fails once 1200 bytes have been read."""
        def read1(self, size=-1):
            if self.tell() >= 1200:
                raise EOFError("truncated")
            return super().read1(min(size, 300))

    blocks = []
    with pytest.raises(EOFError):
        for block in _fastq_blocks(FailingStream(b"".join(records)), block_size=10**6):
            blocks.append(block)

    whole_records_read, size = [], 0
    for record in records:
        size += len(record)
        if size > 1200:
            break
        whole_records_read.append(record)
    assert b"".join(blocks) == b"".join(whole_records_read)


@pytest.mark.parametrize(
    "file_count, cpu, expected",
    [(1, 4, True), (2, 4, False), (12, 10, False), (1, 1, False)],
)
def test_only_a_single_file_is_split_across_workers(tmp_path, file_count, cpu, expected):
    from fast2q.fast2q import file_sizer_split

    for n in range(file_count):
        (tmp_path / f"sample_{n}.fastq").write_text("@r\nACGT\n+\nIIII\n")
    param = file_sizer_split({"test_mode": False, "seq_files": str(tmp_path), "cpu": cpu})

    assert param["big_file_split"] is expected
    assert param["sequencing_files"]["len_files"] == file_count


@pytest.mark.parametrize(
    "available, requested, expected",
    [
        (12, False, 10),   # default: all available minus two
        (4, False, 2),     # a 4-thread laptop gets 2 workers (previously 1)
        (3, False, 1),
        (2, False, 1),
        (1, False, 1),
        (8, 4, 4),         # explicit --cp is honoured
        (8, 64, 8),        # ... but never above what this process may use (e.g. a SLURM allocation)
        (8, 0, 1),         # ... and never below one
    ],
)
def test_cpu_counter(monkeypatch, available, requested, expected):
    from fast2q import config

    monkeypatch.setattr(config, "available_cpus", lambda: available)
    assert config.cpu_counter({"cpu": requested}) == expected


@pytest.mark.parametrize("mismatch", [0, 1, 3])
def test_truncated_feature_window_is_dropped(tmp_path, mismatch):
    """A read ending before start + length gives no feature, even if a shorter guide would fit."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("short", "ACGTAC", "IIIIII")])  # read shorter than start + length
    features = {"ACGTACGT": Features(name="long_guide", counts=0), "ACGT": Features(name="short_guide", counts=0)}

    counted, _, stats = reads_counter(
        0, str(fastq), features, counter_parameters(length=8, miss=mismatch),
        {"failed_reads": set(), "passed_reads": {}})

    assert all(feature.counts == 0 for feature in counted.values())
    assert (stats["not_found"], stats["quality_failed"]) == (1, 0)


@pytest.mark.parametrize("mode", ["C", "EC"])
def test_upstream_only_search_requires_the_full_feature_length(tmp_path, mode):
    """With only an upstream delimiter, a feature cut short by the read end is dropped."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [
        ("complete", "AAAACCCCGG", "I" * 10),   # AAAA then 4 bases: CCCC
        ("truncated", "TTAAAACC", "I" * 8),     # AAAA then only 2 bases
    ])
    features = {"CCCC": Features(name="guide", counts=0), "CC": Features(name="short", counts=0)}
    parameters = counter_parameters(miss=0, length=4, upstream="AAAA", **{"Running Mode": mode})

    counted, _, stats = reads_counter(0, str(fastq), features if mode == "C" else {}, parameters,
                                      {"failed_reads": set(), "passed_reads": {}})

    assert {k: v.counts for k, v in counted.items() if v.counts} == {"CCCC": 1}
    assert (stats["not_found"], stats["quality_failed"]) == (1, 0)


def test_phred_threshold_discards_only_bases_below_it():
    """--ph 30: a Q29 base fails, a Q30 base passes; 0 disables the filter."""
    from fast2q.config import phred_failing_characters

    failing = phred_failing_characters(30)
    assert chr(33 + 29) in failing and chr(33 + 30) not in failing
    assert phred_failing_characters(0) == set() == phred_failing_characters(-5)


def test_downstream_only_search_skips_delimiters_without_room_for_the_feature(tmp_path):
    """The feature before a downstream delimiter must be complete; earlier hits are skipped."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [
        ("later_valid_hit", "GGGGTTTTGGGG", "I" * 12),   # first GGGG has no room, second does
        ("only_early_hit", "GGGGTTTT", "I" * 8),         # no complete feature anywhere
    ])
    parameters = counter_parameters(miss=0, length=4, downstream="GGGG", **{"Running Mode": "EC"})

    extracted, _, stats = reads_counter(0, str(fastq), {}, parameters,
                                        {"failed_reads": set(), "passed_reads": {}})

    assert {sequence: feature.counts for sequence, feature in extracted.items()} == {"TTTT": 1}
    assert (stats["not_found"], stats["quality_failed"]) == (1, 0)   # no feature, nothing counted


@pytest.mark.parametrize("mode", ["C", "EC"])
def test_reads_without_a_feature_are_counted_apart_from_low_quality_reads(tmp_path, mode):
    """Missing delimiter or empty feature -> not found; low-quality delimiter or feature -> quality failed."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [
        ("found", "AAAACCCCGG", "I" * 10),            # AAAA | CCCC | GG
        ("no_upstream", "TTTTCCCCGG", "I" * 10),
        ("no_downstream", "AAAACCCCTT", "I" * 10),
        ("adjacent_delimiters", "AAAAGGTTTT", "I" * 10),   # empty feature: never counted
        ("low_quality_delimiter", "AAAACCCCGG", "!" + "I" * 9),
        ("low_quality_feature", "AAAACCCCGG", "IIII!IIIII"),
    ])
    parameters = counter_parameters(miss=0, upstream="AAAA", downstream="GG",
                                    quality_set_up={"!"}, **{"Running Mode": mode})

    counted, _, stats = reads_counter(0, str(fastq), {"CCCC": Features("guide", 0)} if mode == "C" else {},
                                      parameters, {"failed_reads": set(), "passed_reads": {}})

    assert {sequence: feature.counts for sequence, feature in counted.items()} == {"CCCC": 1}
    assert (stats["perfect_counter"], stats["not_found"], stats["quality_failed"]) == (1, 3, 2)


def test_fixed_positions_have_no_reads_without_a_feature(tmp_path):
    """Without delimiters a feature is only missing when the read is too short."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [("long", "ACGTAA", "IIIIII"), ("low", "ACGTAA", "!IIIII"), ("short", "AC", "II")])

    _, _, stats = reads_counter(0, str(fastq), {"ACGT": Features("guide", 0)}, counter_parameters(miss=0),
                                {"failed_reads": set(), "passed_reads": {}})

    assert (stats["perfect_counter"], stats["quality_failed"], stats["not_found"]) == (1, 1, 1)


def test_multi_feature_read_is_dropped_when_any_feature_fails(tmp_path):
    """Without standalone guides, a read is used only when every feature passes."""
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [
        ("both_pass", "AAAACCCC", "IIIIIIII"),
        ("second_low_quality", "AAAACCCC", "IIII!III"),
        ("first_low_quality", "AAAACCCC", "I!IIIIII"),
    ])
    features = {"AAAA:CCCC": Features(name="pair", counts=0)}

    counted, _, stats = reads_counter(0, str(fastq), features, counter_parameters(start="0,4", length=4, miss=0),
                                      {"failed_reads": set(), "passed_reads": {}})

    assert counted["AAAA:CCCC"].counts == 1
    assert (stats["quality_failed"], stats["not_found"]) == (2, 0)


def test_warns_about_guides_with_the_wrong_number_of_components(capsys):
    from fast2q.inputs import extraction_positions, warn_unmatchable_guides

    features = {
        "AAAA:CCCC": Features("pair", 0),
        "GGGG": Features("standalone", 0),        # usable as a fallback: no warning
        "AAAA:CCCC:TTTT": Features("triple", 0),  # can never be counted with 2 positions
    }
    positions = extraction_positions({"upstream": None, "downstream": None, "start": "0,4"})
    warn_unmatchable_guides(features, positions)

    output = capsys.readouterr().out
    assert positions == 2
    assert "1 feature(s)" in output and "triple" in output and "standalone" not in output


def run_pair_reads(tmp_path, reads, guides, miss=1):
    fastq = tmp_path / "sample.fastq"
    write_fastq(fastq, [(f"r{n}", sequence, quality) for n, (sequence, quality) in enumerate(reads)])
    features = {sequence: Features(name=sequence, counts=0) for sequence in guides}
    counted, _, stats = reads_counter(0, str(fastq), features, counter_parameters(start="0,4", length=4, miss=miss),
                                      {"failed_reads": set(), "passed_reads": {}})
    return {key: value.counts for key, value in counted.items()}, stats


def test_full_guide_takes_priority_over_standalone_guides(tmp_path):
    """A read matching A:B counts only for A:B, never also for standalone A or B."""
    counts, stats = run_pair_reads(tmp_path, [("AAAACCCC", "I" * 8), ("AAAACCCG", "I" * 8)],
                                   ["AAAA:CCCC", "AAAA", "CCCC"])
    assert counts == {"AAAA:CCCC": 2, "AAAA": 0, "CCCC": 0}
    assert (stats["perfect_counter"], stats["imperfect_counter"]) == (1, 1)


def test_standalone_fallback_when_no_full_guide_matches(tmp_path):
    """No full guide: the read goes to the single standalone guide matched by one of its features."""
    counts, stats = run_pair_reads(tmp_path, [
        ("AAAAGGGG", "I" * 8),       # A matches standalone AAAA, GGGG matches nothing -> AAAA
        ("AAAACCCC", "IIII!III"),    # second feature low quality -> first alone -> AAAA
        ("AAAACCCC", "I!IIIIII"),    # first feature low quality -> second alone -> CCCC
        ("TTTTGGGG", "I" * 8),       # nothing matches anywhere -> not aligned
        ("TTTTGGGG", "IIII!III"),    # partial and nothing matches -> quality failed
    ], ["AAAA:TTTT", "AAAA", "CCCC"])
    assert counts == {"AAAA:TTTT": 0, "AAAA": 2, "CCCC": 1}
    assert (stats["perfect_counter"], stats["non_aligned_counter"], stats["quality_failed"]) == (3, 1, 1)


def test_standalone_fallback_never_counts_one_read_twice(tmp_path):
    """If two features each match a different standalone guide, the read is not assigned."""
    counts, stats = run_pair_reads(tmp_path, [("AAAACCCC", "I" * 8)], ["AAAA:TTTT", "AAAA", "CCCC"])
    assert counts == {"AAAA:TTTT": 0, "AAAA": 0, "CCCC": 0}
    assert stats["non_aligned_counter"] == 1


def test_listing_the_combination_as_a_full_guide_catches_it(tmp_path):
    """Adding A:C to the guide file assigns A:C reads to it instead of falling back."""
    counts, _ = run_pair_reads(tmp_path, [("AAAACCCC", "I" * 8)], ["AAAA:TTTT", "AAAA:CCCC", "AAAA", "CCCC"])
    assert counts == {"AAAA:TTTT": 0, "AAAA:CCCC": 1, "AAAA": 0, "CCCC": 0}


def test_standalone_components_do_not_widen_the_inferred_length():
    """A long standalone second component must not change the first position's width."""
    features = {
        "AAAA:CCCCCC": Features("pair", 0),
        "AAAA": Features("first", 0),
        "CCCCCC": Features("second", 0),
    }
    parameters = configure_feature_lengths(counter_parameters(start="0,4", length=None), features)
    assert parameters["component_lengths"] == (4, 6)


def test_run_stats_writes_sample_rows_metrics_and_figures(tmp_path):
    """The stats file keeps the original columns, adds library metrics, and all figures are drawn."""
    import csv as csv_module
    import numpy as np
    from fast2q.reporting import STATS_COLUMNS, run_stats

    parameters = {"directory": str(tmp_path), "version": "test", "miss": 1, "phred": 30, "length": 4,
                  "start": "0", "Running Mode": "C", "upstream": None, "downstream": None,
                  "miss_search_up": 0, "miss_search_down": 0, "qual_up": 30, "qual_down": 30,
                  "out_file_name": "compiled", "used_cmd": "--m 1 --st 0,4"}
    stats = {"time": "1.5", "unit": "seconds", "reads": "10", "aligned": "6", "perfect": "5",
             "mismatch": "1", "not_aligned": "2", "quality_failed": "1", "not_found": "1"}
    counts = np.array([[4, 0], [2, 3], [0, 3]])

    run_stats(parameters, ["sample a", "sample_b"], [stats, stats], counts)

    with open(tmp_path / "compiled_stats.csv", newline="") as handle:
        rows = list(csv_module.reader(handle))
    header = rows.index(STATS_COLUMNS)
    assert rows[1] == ["#cmd used: --m 1 --st 0,4"]
    assert rows[header + 1][:10] == ["sample a", "1.5", "seconds", "10", "6", "5", "1", "2", "1", "1"]
    assert rows[header + 1][10:] == ["1", "0.4444", "2"]   # one zero feature, Gini, median
    assert len(STATS_COLUMNS) == len(rows[header + 1])
    assert {path.name for path in tmp_path.glob("*.png")} == {
        "compiled_read_summary.png", "compiled_reads_per_feature.png",
        "compiled_library_qc.png", "compiled_sample_correlation.png"}


def test_stats_line_is_parsed_even_with_spaces_in_the_sample_name():
    from fast2q.reporting import STATS_LINE

    line = ("#script ran in 2.5 minutes for file my sample 1. 60 reads out of 100 were aligned. 55 were perfectly "
            "aligned. 5 were aligned with mismatch. 10 passed quality filtering but were not aligned. 30 did not pass "
            "quality filtering.")
    parsed = STATS_LINE.match(line).groupdict()
    assert (parsed["file"], parsed["reads"], parsed["quality_failed"], parsed["unit"]) == ("my sample 1", "100", "30", "minutes")
    assert parsed["not_found"] is None   # line without the not-found count still parses

    parsed = STATS_LINE.match(line + " 7 had no feature found.").groupdict()
    assert (parsed["quality_failed"], parsed["not_found"]) == ("30", "7")


def test_similarity_order_places_correlated_samples_together():
    """Interleaved groups (like samples named by run order) come out as contiguous blocks."""
    import numpy as np
    from fast2q.plots import similarity_order

    group = [0, 1, 2, 0, 1, 2, 0, 1, 2]      # three groups, interleaved by name order
    correlation = np.array([[1.0 if a == b else (0.95 if group[a] == group[b] else 0.3)
                             for b in range(9)] for a in range(9)])
    order = similarity_order(correlation)

    assert sorted(order) == list(range(9))
    blocks = [group[i] for i in order]
    assert sum(1 for x, y in zip(blocks, blocks[1:]) if x != y) == 2   # exactly three blocks
    assert similarity_order(np.array([[1.0]])) == [0]


def test_multiqc_files_are_valid_and_complete(tmp_path):
    """MultiQC custom content: valid JSON per section, one entry per sample, undefined values as null."""
    import json
    from fast2q.reporting import write_multiqc_files

    samples = [{"name": "a", "reads": 10, "aligned": 6, "perfect": 5, "mismatch": 1, "not_aligned": 2,
                "quality_failed": 1, "not_found": 1},
               {"name": "empty", "reads": 0, "aligned": 0, "perfect": 0, "mismatch": 0, "not_aligned": 0,
                "quality_failed": 0, "not_found": 0}]
    metrics = [{"zero_features": 1, "zero_percent": 50.0, "gini": 0.25, "median_reads": 3.0},
               {"zero_features": 2, "zero_percent": 100.0, "gini": float("nan"), "median_reads": 0.0}]

    write_multiqc_files(str(tmp_path), "compiled", samples, metrics)

    sections = {path.name: json.loads(path.read_text()) for path in (tmp_path / "multiqc").iterdir()}
    assert set(sections) == {"compiled_general_stats_mqc.json", "compiled_fate_mqc.json",
                             "compiled_library_mqc.json"}
    general = sections["compiled_general_stats_mqc.json"]
    assert general["plot_type"] == "generalstats"
    assert general["data"]["a"]["aligned"] == 60.0
    assert general["data"]["empty"]["gini"] is None          # NaN written as null
    fate = sections["compiled_fate_mqc.json"]
    assert fate["data"]["a"] == {"perfect": 5, "mismatch": 1, "not_aligned": 2, "quality_failed": 1, "not_found": 1}
    assert general["data"]["a"]["not_found"] == 10.0


@pytest.mark.parametrize("content, encoding", [
    ("prot\u00e9ine_A,ACGT\ng2,TTGA\n", "cp1252"),           # saved by Excel on Windows
    ("\u0141\u00f3d\u017a_A,ACGT\ng2,TTGA\n", "utf-8"),
    ("\ufeffsgA,ACGT\ng2,TTGA\n", "utf-8"),                   # UTF-8 with BOM, no header
])
def test_features_loader_reads_common_csv_encodings(tmp_path, content, encoding):
    feature_file = tmp_path / "features.csv"
    feature_file.write_bytes(content.encode(encoding))

    features = features_loader(str(feature_file))

    assert features["ACGT"].name == content.split(",")[0].lstrip("\ufeff")


def test_warns_about_guides_with_more_n_than_allowed_mismatches(capsys):
    """An N in a guide always mismatches, so a guide needs at least as many mismatches as it has Ns."""
    from fast2q.inputs import warn_unmatchable_guides

    features = {"AAAANCCC": Features("one_n", 0), "AANANCCC": Features("two_n", 0), "AAAACCCC": Features("no_n", 0)}

    warn_unmatchable_guides(features, 1, mismatches=1)
    output = capsys.readouterr().out
    assert "1 feature(s) contain more N than the allowed mismatches" in output and "two_n" in output
    assert "one_n" not in output

    warn_unmatchable_guides(features, 1, mismatches=0)
    assert "one_n, two_n" in capsys.readouterr().out


def test_numba_kernels_work_without_a_writable_cache(monkeypatch):
    """A read-only install (e.g. a container run as another user) must still import and match."""
    import numba.core.caching as caching
    from fast2q.sequence import cached_njit, seq2bin

    cache_impl = getattr(caching, "CacheImpl", None) or getattr(caching, "_CacheImpl", None)
    if cache_impl is None or not hasattr(cache_impl, "_locator_classes"):
        pytest.skip("numba cache internals changed")
    monkeypatch.setattr(cache_impl, "_locator_classes", [])  # no writable cache location

    @cached_njit
    def count_mismatches(a, b):
        return (a != b).sum()

    assert count_mismatches(seq2bin("ACGT"), seq2bin("ACGA")) == 1


# --- Worker pools (fastq_io._worker_pool) ---

_received = {}


def _remember(value):
    _received["value"] = value


def _received_value(_):
    return os.getpid(), _received.get("value")


def _die(_):
    os._exit(1)


def test_worker_pool_passes_the_initializer_arguments():
    from fast2q.fastq_io import _worker_pool

    with _worker_pool(2, _remember, ({"guides": list(range(100_000))},)) as pool:
        assert all(value["guides"][-1] == 99_999 for _, value in pool.map(_received_value, range(4)))


def test_worker_started_to_replace_a_dead_one_gets_the_initializer_arguments():
    """A worker that dies is replaced by the pool; the new worker has to be set up like the first."""
    from fast2q.fastq_io import _worker_pool

    with _worker_pool(1, _remember, ("settings",)) as pool:
        first_worker, _ = pool.apply_async(_received_value, (None,)).get(timeout=60)
        pool.apply_async(_die, (None,))  # its result never arrives: not waited for
        new_worker, value = pool.apply_async(_received_value, (None,)).get(timeout=60)
        assert new_worker != first_worker and value == "settings"
