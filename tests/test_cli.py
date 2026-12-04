import os
import subprocess
import sys
from pathlib import Path


def same_csv(output, expected):
    """Same CSV content; line endings may differ (git can check out tests/compiled.csv with LF or CRLF)."""
    return Path(output).read_text().splitlines() == Path(expected).read_text().splitlines()


def test_2fast2q_cli_creates_expected_output(tmp_path):
    """Run the demo CLI and verify its output files and compiled counts."""
    project_root = Path(__file__).resolve().parents[1]
    environment = os.environ.copy()
    environment["PYTHONPATH"] = os.pathsep.join(
        [str(project_root), environment.get("PYTHONPATH", "")]
    ).rstrip(os.pathsep)
    environment["PYTHONIOENCODING"] = "utf-8"

    result = subprocess.run(
        [sys.executable, "-m", "fast2q", "-t"],
        cwd=tmp_path,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        env=environment,
    )

    assert result.returncode == 0, f"CLI failed: {result.stderr}"

    subdirs = [d for d in tmp_path.iterdir() if d.is_dir()]
    assert len(subdirs) == 1, f"Expected exactly one output folder, found: {len(subdirs)}"

    output_dir = subdirs[0]
    files_in_output = {path.name for path in output_dir.iterdir()}
    assert files_in_output == {
        "compiled.csv",
        "compiled_stats.csv",
        "compiled_read_summary.png",
        "compiled_reads_per_feature.png",
        "compiled_library_qc.png",   # a single sample: no sample-correlation figure
        "multiqc",
    }, files_in_output
    assert {path.name for path in (output_dir / "multiqc").iterdir()} == {
        "compiled_general_stats_mqc.json", "compiled_fate_mqc.json", "compiled_library_mqc.json"}

    output_file = output_dir / "compiled.csv"
    assert output_file.exists(), f"compiled.csv not found in output folder {output_dir}"

    expected_file = Path(__file__).with_name("compiled.csv")
    assert same_csv(output_file, expected_file), "Output file does not match expected result"


def run_cli(args, cwd, output_encoding="utf-8"):
    project_root = Path(__file__).resolve().parents[1]
    environment = os.environ.copy()
    environment["PYTHONPATH"] = os.pathsep.join([str(project_root), environment.get("PYTHONPATH", "")]).rstrip(os.pathsep)
    environment["PYTHONIOENCODING"] = output_encoding
    environment.pop("PYTHONUTF8", None)
    return subprocess.run([sys.executable, "-m", "fast2q", *args], cwd=cwd, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True, encoding="utf-8", errors="replace", env=environment)


def test_redirected_output_with_legacy_code_page_does_not_crash(tmp_path):
    """Windows redirects output in cp1252 by default; the Unicode banner must not stop the run."""
    result = run_cli(["-t", "--no-progress"], tmp_path, output_encoding="cp1252")

    assert result.returncode == 0, result.stderr
    assert "Test successful" in result.stdout


def test_check_library_command_lists_competing_guides(tmp_path):
    guides = tmp_path / "guides.csv"
    guides.write_text("a,AAAACCCCGG\nb,AAAACCCCGT\nc,TTTTGGGGAA\n")

    result = run_cli(["--check-library", str(guides), "--mismatches", "1"], tmp_path)

    assert result.returncode == 0, result.stderr
    # stdout holds only the table (so `> pairs.tsv` gives a clean file); the summary goes to stderr
    assert result.stdout.splitlines() == ["guide_a\tguide_b\tmismatches\trisk\tnested\tsequence_a\tsequence_b",
                                          "a\tb\t1\twrong guide or discarded\tno\tAAAACCCCGG\tAAAACCCCGT"]
    assert "Checked for --mismatches 1: 1 guide pair(s)" in result.stderr
    assert list(tmp_path.iterdir()) == [guides]   # no output folder is created


def test_check_library_command_reports_missing_file(tmp_path):
    result = run_cli(["--check-library", str(tmp_path / "missing.csv")], tmp_path)

    assert result.returncode == 1
    assert "FATAL" in result.stdout


def test_mark_differences_lowercases_differing_bases():
    from fast2q.config import mark_differences

    assert mark_differences("GGATGCATT", "GGATGGATT") == ("GGATGcATT", "GGATGgATT")
    assert mark_differences("ACGTN", "ACGTN") == ("ACGTn", "ACGTn")      # N always counts as a mismatch
    assert mark_differences("ACG", "ACGT") == ("ACG", "ACGT")            # nested pair: unchanged


def test_options_of_version_2_still_work(tmp_path):
    """A 2.x-style call (as in the nf-core module) gives the same result as the self-test, with a note."""
    from importlib.resources import files

    data = files("fast2q") / "data"
    result = run_cli(["-c", "--s", str(data / "example.fastq.gz"), "--g", str(data / "D39V_guides.csv"),
                      "--o", str(tmp_path), "--pb"], tmp_path)

    assert result.returncode == 0, result.stderr
    assert "--s -> --input" in result.stdout and "--g -> --features" in result.stdout
    output = next(path for path in tmp_path.iterdir() if path.is_dir())
    assert same_csv(output / "compiled.csv", Path(__file__).with_name("compiled.csv"))


def test_legacy_option_translation():
    from fast2q.config import input_parser, translate_legacy_options

    assert translate_legacy_options(["-c", "-t"]) == (["-c", "-t"], [])
    assert translate_legacy_options(["-c", "True", "-t"]) == (["-c", "-t"], [])   # 2.x "-c True"
    assert translate_legacy_options(["-v", "True"]) == (["-v"], [])
    assert translate_legacy_options(["-t", "true", "--pb"])[0] == ["-t", "--no-progress"]
    assert translate_legacy_options(["--pb", "False", "--k"])[0] == ["--no-progress", "--keep-intermediate"]
    assert translate_legacy_options(["--m=2"])[0] == ["--mismatches=2"]
    assert translate_legacy_options(["--fs"]) == ([], ["--fs is ignored (2FAST2Q decides automatically whether to split files across CPUs)"])

    old = input_parser(["-c", "--s", "fq", "--g", "g.csv", "--o", "out", "--m", "1", "--ph", "20", "--mo", "EC",
                        "--us", "AAA", "--msu", "1", "--qsu", "25", "--cp", "3", "--k", "--fn", "run"])
    new = input_parser(["--input", "fq", "--features", "g.csv", "--output", "out", "--mismatches", "1",
                        "--min-quality", "20", "--mode", "extract", "--upstream", "AAA", "--upstream-mismatches", "1",
                        "--upstream-min-quality", "25", "--cpus", "3", "--keep-intermediate", "--name", "run"])
    old.pop("used_cmd"), new.pop("used_cmd")
    assert old == new


def test_short_options_and_gui_switch():
    from fast2q.config import input_parser

    assert input_parser([]) is None                       # no arguments: graphical interface
    param = input_parser(["-i", "fq", "-f", "g.csv", "-o", "out", "-m", "2", "-q", "25", "-l", "18", "-p", "2"])
    assert (param["seq_files"], param["feature"], param["out"]) == ("fq", "g.csv", "out")
    assert (param["miss"], param["phred"], param["length"], param["cpu"]) == (2, 25, 18, 2)
    assert param["Running Mode"] == "C" and param["Progress bar"] and param["delete"]


def test_self_test_writes_to_the_output_folder_even_with_glob_characters(tmp_path):
    """-t honours -o, and a folder name like "out [1]" is not read as a pattern."""
    output = tmp_path / "out [1]"
    result = run_cli(["-t", "--no-progress", "-o", str(output)], tmp_path)

    assert result.returncode == 0, result.stderr
    (run,) = output.iterdir()
    assert same_csv(run / "compiled.csv", Path(__file__).with_name("compiled.csv"))
    assert not list(run.glob("*_reads.csv"))   # intermediate files were found and removed


def test_invalid_delimiter_ends_with_a_clear_error_and_no_output_folder(tmp_path):
    (tmp_path / "sample.fastq").write_text("@r\nACGT\n+\nIIII\n")
    result = run_cli(["--mode", "extract", "--upstream", "ACGU", "--no-progress"], tmp_path)

    assert result.returncode == 1
    assert "FATAL" in result.stdout and "--upstream 'ACGU' is not a valid sequence" in result.stdout
    assert "Traceback" not in result.stderr
    assert not [path for path in tmp_path.iterdir() if path.is_dir()]
