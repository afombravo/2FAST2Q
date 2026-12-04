"""Tests for the public Python API (fast2q.count, GuideIndex, check_library, Extractor)."""
import csv
import warnings
from pathlib import Path

import pytest

import fast2q


def write_fastq(path, reads):
    with open(path, "w") as handle:
        for number, (sequence, quality) in enumerate(reads):
            handle.write(f"@r{number}\n{sequence}\n+\n{quality}\n")


GUIDES = {"g1": "AAAACCCC", "g2": "GGGGTTTT", "g3": "ACGTACGT"}


@pytest.fixture
def run_folder(tmp_path):
    folder = tmp_path / "fastq"
    folder.mkdir()
    good = "I" * 10
    write_fastq(folder / "sample_a.fastq", [("AAAACCCCTT", good)] * 3 + [("GGGGTTTATT", good)] + [("TTTTTTTTTT", good)])
    write_fastq(folder / "sample_b.fastq", [("ACGTACGTTT", good)] * 2 + [("AAAACCCCTT", "!" * 10)])
    return folder


def test_count_returns_counts_and_stats(run_folder):
    result = fast2q.count(run_folder, guides=GUIDES, length=8, cpus=2, mismatches=1)

    assert sorted(result.samples) == ["sample_a", "sample_b"]
    table = {feature: dict(zip(result.samples, row)) for feature, row in zip(result.features, result.counts.tolist())}
    assert table["g1"]["sample_a"] == 3 and table["g2"]["sample_a"] == 1 and table["g3"]["sample_b"] == 2
    stats = {row["sample"]: row for row in result.stats}
    assert stats["sample_a"]["reads"] == 5 and stats["sample_a"]["perfect"] == 3 and stats["sample_a"]["mismatch"] == 1
    assert stats["sample_a"]["not_aligned"] == 1
    assert stats["sample_b"]["quality_failed"] == 1


def test_count_is_quiet(run_folder, capsys):
    fast2q.count(run_folder, guides=GUIDES, length=8, cpus=1)
    assert capsys.readouterr().out == ""


def test_count_settings_object_and_overrides(run_folder):
    settings = fast2q.Settings(mismatches=0, length=8, cpus=1)
    strict = fast2q.count(run_folder, guides=GUIDES, settings=settings)
    lenient = fast2q.count(run_folder, guides=GUIDES, settings=settings, mismatches=1)

    g2 = strict.features.index("g2")
    assert strict.counts[g2].sum() == 0            # GGGGTTTA needs one mismatch
    assert lenient.counts[lenient.features.index("g2")].sum() == 1
    assert strict.settings.mismatches == 0 and lenient.settings.mismatches == 1


def test_count_single_file_and_extract_mode(run_folder):
    result = fast2q.count(run_folder / "sample_a.fastq", mode="extract", length=8, cpus=2)

    assert result.samples == ["sample_a"]
    assert dict(zip(result.features, result.counts[:, 0].tolist())) == {"AAAACCCC": 3, "GGGGTTTA": 1, "TTTTTTTT": 1}


def test_count_write_produces_the_usual_outputs(run_folder, tmp_path):
    result = fast2q.count(run_folder, guides=GUIDES, length=8, cpus=1)
    folder = result.write(tmp_path / "out", name="run")

    names = {path.name for path in (tmp_path / "out").iterdir()}
    assert {"run.csv", "run_stats.csv", "run_read_summary.png", "multiqc"} <= names
    with open(tmp_path / "out" / "run.csv", newline="") as handle:
        rows = list(csv.reader(handle))
    assert rows[0] == ["#Feature"] + result.samples
    assert folder == str(tmp_path / "out")


def test_count_dataframes(run_folder):
    pandas = pytest.importorskip("pandas")
    result = fast2q.count(run_folder, guides=GUIDES, length=8, cpus=1)

    assert isinstance(result.counts_df, pandas.DataFrame)
    assert result.counts_df.loc["g1", "sample_a"] == 3
    assert result.stats_df.loc["sample_b", "quality_failed"] == 1


def test_count_errors(run_folder):
    with pytest.raises(fast2q.Fast2QError, match="Guides are needed"):
        fast2q.count(run_folder)
    with pytest.raises(fast2q.Fast2QError, match="not found"):
        fast2q.count(run_folder / "missing.fastq", guides=GUIDES)
    with pytest.raises(fast2q.Fast2QError, match="Invalid feature sequence"):
        fast2q.count(run_folder, guides={"bad": "ACXT"})
    with pytest.raises(fast2q.Fast2QError, match="mode"):
        fast2q.count(run_folder, guides=GUIDES, mode="align")


def test_duplicate_guides_become_python_warnings(run_folder):
    with pytest.warns(fast2q.Fast2QWarning, match="share the same sequence") as caught:
        fast2q.count(run_folder, guides={"g1": "AAAACCCC", "copy": "AAAACCCC"}, length=8, cpus=1)
    # the warning points at the user's call, not at 2FAST2Q internals
    assert all(Path(w.filename).resolve() == Path(__file__).resolve() for w in caught)


def test_guide_index_matching_rules():
    index = fast2q.GuideIndex({"g1": "AAAACCCC", "g2": "AAAACCCT", "g3": "GGGGTTTT"}, max_mismatches=1)

    assert len(index) == 3
    assert index.match("aaaacccc") == fast2q.Match("g1", "AAAACCCC", 0)
    assert index.match("GGGGTTTA") == fast2q.Match("g3", "GGGGTTTT", 1)
    assert index.match("AAAACCCA") is None          # one mismatch from both g1 and g2: ambiguous
    assert index.match("CCCCCCCC") is None
    assert index.match("TTGGGGTTTTAA").name == "g3"   # a guide inside a longer sequence


def test_check_library_reports_close_and_nested_guides():
    guides = {"a": "AAAACCCCGG", "b": "AAAACCCCGT", "c": "TTTTGGGGAA", "d": "TTTTGGGAAT", "e": "AACCCCG"}
    conflicts = fast2q.check_library(guides, max_mismatches=1)

    pairs = {(conflict.name_a, conflict.name_b): conflict for conflict in conflicts}
    assert pairs[("a", "b")].mismatches == 1 and not pairs[("a", "b")].nested
    assert pairs[("a", "b")].risk == "wrong guide or discarded"     # fewer than 2 x m differences
    assert pairs[("c", "d")].mismatches == 2 and pairs[("c", "d")].risk == "discarded (tie)"   # exactly 2 x m
    assert pairs[("e", "a")].nested and pairs[("e", "a")].mismatches == 0
    assert conflicts[0].mismatches == 0                      # closest first
    assert not fast2q.check_library({"x": "AAAAAAAA", "y": "CCCCCCCC"}, max_mismatches=1)


def test_extractor_uses_the_counting_rules():
    by_delimiter = fast2q.Extractor(upstream="TAAAG", length=8)
    assert by_delimiter.extract("GGTAAAGACGTACGTTT") == "ACGTACGT"
    assert by_delimiter.extract("GGTAAAGACG") is None                               # cut off by the read end
    assert by_delimiter.extract("GGTAAAGACGTACGTTT", "IIIIIII!IIIIIIIII") is None   # low-quality feature base

    two_features = fast2q.Extractor(start=[0, 6], length=4)
    assert two_features.extract("acgtTTggccAA") == "ACGT:GGCC"

    with pytest.raises(TypeError, match="Unknown Extractor option"):
        fast2q.Extractor(mismatches=2)


def test_default_is_exact_matching(run_folder):
    """Without mismatches, a read one base away from a guide is not counted."""
    assert fast2q.Settings().mismatches == 0
    result = fast2q.count(run_folder, guides=GUIDES, length=8, cpus=1)
    assert result.counts[result.features.index("g2")].sum() == 0   # GGGGTTTA vs GGGGTTTT


def test_package_exports_version_and_legacy_api():
    from fast2q.fast2q import border_finder, seq2bin, sequence_tinder  # noqa: F401  (documented legacy API)

    assert fast2q.__version__ == fast2q.config.version
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert fast2q.Settings().to_param()["Running Mode"] == "C"


# --- Input robustness (final pre-release review) ---------------------------------------

def test_folder_names_with_glob_characters_are_read(run_folder):
    folder = run_folder.with_name("run [1]")
    run_folder.rename(folder)

    result = fast2q.count(folder, guides=GUIDES, length=8, cpus=1)

    assert result.samples == ["sample_a", "sample_b"]


def test_two_files_with_the_same_sample_name_in_a_folder_are_rejected(run_folder):
    (run_folder / "sample_a.fastq.gz").write_bytes(b"")
    with pytest.raises(fast2q.Fast2QError, match="same sample name: sample_a"):
        fast2q.count(run_folder, guides=GUIDES, length=8, cpus=1)


def test_guides_sharing_a_name_are_summed(run_folder, tmp_path):
    guides = tmp_path / "guides.csv"
    guides.write_text("g1,AAAACCCC\ng1,GGGGTTTA\ng3,ACGTACGT\n")

    with pytest.warns(fast2q.Fast2QWarning):
        result = fast2q.count(run_folder, guides=guides, length=8, cpus=1)

    row = result.features.index("g1")
    assert result.counts[row, result.samples.index("sample_a")] == 4   # 3 + 1 reads, none lost


@pytest.mark.parametrize("options, message", [
    ({"upstream": "ACGU"}, "--upstream 'ACGU' is not a valid sequence"),
    ({"upstream": "AAA,,CCC"}, "has an empty entry"),
    ({"upstream": "AAA,CCC", "downstream": "GG"}, "must come in pairs"),
    ({"start": "0,a"}, "--start must be a whole number"),
    ({"start": "-1"}, "--start cannot be negative"),
    ({"mismatches": -1}, "--mismatches cannot be negative"),
    ({"length": 0}, "--length must be at least 1"),
])
def test_invalid_options_raise_fast2q_errors(options, message):
    with pytest.raises(fast2q.Fast2QError, match=message):
        fast2q.Settings(**options).to_param()


def test_delimiters_are_normalised():
    param = fast2q.Settings(upstream="aaac, gtt", downstream="cc,GG ").to_param()
    assert (param["upstream"], param["downstream"]) == ("AAAC,GTT", "CC,GG")
    assert fast2q.Settings(upstream="").to_param()["upstream"] is None   # an empty field means no delimiter


def test_non_ascii_bytes_in_reads_do_not_stop_the_run(tmp_path):
    fastq = tmp_path / "odd.fastq"
    fastq.write_bytes(b"@r0\nAAAAC\xffCCTT\n+\nIIIIIIIIII\n@r1\nAAAACCCCTT\n+\nIIIIIIIIII\n")

    result = fast2q.count(fastq, guides=GUIDES, length=8, cpus=1, mismatches=1)

    assert result.counts[result.features.index("g1"), 0] == 2   # the odd byte counts as one mismatch (N)
    assert fast2q.Extractor(length=4).extract(b"AC\xffTGG") is not None


def test_nested_guides_are_never_reported_as_ties():
    long, short = "ACGTTGCAACGTTGCAACGT", "ACGTTGCAACGTTGCAAC"
    conflicts = fast2q.check_library({"long": long, "short": short}, max_mismatches=0)
    assert [(c.nested, c.risk) for c in conflicts] == [(True, fast2q.api.RISK_WRONG_GUIDE)]
