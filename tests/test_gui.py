"""The graphical-interface path, with the window replaced by the values a user would enter."""
from importlib.resources import files
from pathlib import Path

import pytest

from fast2q import config, fast2q
from fast2q.errors import Fast2QError


def same_csv(output, expected):
    """Same CSV content; line endings may differ (git can check out tests/compiled.csv with LF or CRLF)."""
    return Path(output).read_text().splitlines() == Path(expected).read_text().splitlines()


def gui_answers(tmp_path, **overrides):
    """The raw values the GUI returns (strings, as typed or picked) for a default Counter run."""
    data = files("fast2q") / "data"
    answers = {
        "seq_files": str(data / "example.fastq.gz"),
        "feature": str(data / "D39V_guides.csv"),
        "out": str(tmp_path),
        "out_file_name": "compiled",
        "length": "Auto",
        "miss": "0",   # the GUI default
        "phred": "30",
        "Running Mode": "Counter",
        "Search Features": "Default",
        "Variable length feature?": "No",
        "Progress bar": "No",
        "Delete intermediary files": "Yes",
    }
    answers.update(overrides)
    return answers


def run_gui(monkeypatch, answers):
    monkeypatch.setattr(config, "inputs_initializer", lambda: dict(answers))
    param = config.initializer(None)
    fast2q.run(param)
    return Path(param["directory"])


def test_gui_counter_run_matches_the_command_line_result(tmp_path, monkeypatch):
    output = run_gui(monkeypatch, gui_answers(tmp_path))

    expected = Path(__file__).with_name("compiled.csv")   # the result of `2fast2q -c -t`
    assert same_csv(output / "compiled.csv", expected)


def test_gui_extract_mode_needs_no_guide_file(tmp_path, monkeypatch):
    answers = gui_answers(tmp_path, **{"Running Mode": "Extractor + Counter"})
    del answers["feature"]
    output = run_gui(monkeypatch, answers)

    assert (output / "compiled.csv").stat().st_size > 0


def test_gui_variable_length_popup_works_with_default_search_features(monkeypatch, tmp_path):
    answers = gui_answers(tmp_path, **{"Variable length feature?": "Yes", "upstream": "AAAA", "downstream": "GGGG",
                                       "miss_search_up": "0", "miss_search_down": "0",
                                       "qual_up": "30", "qual_down": "30"})
    monkeypatch.setattr(config, "inputs_initializer", lambda: dict(answers))

    param = config.initializer(None)   # used to stop: the delimiters were reset to None

    assert (param["upstream"], param["downstream"]) == ("AAAA", "GGGG")
    assert param["test_mode"] is False


def test_gui_without_a_display_gives_a_clear_error(monkeypatch):
    """On a server or in a container, `2fast2q` without options must explain itself, not crash."""
    tkinter = pytest.importorskip("tkinter")

    def no_display():
        raise tkinter.TclError("no display name and no $DISPLAY environment variable")

    monkeypatch.setattr(tkinter, "Tk", no_display)
    with pytest.raises(Fast2QError, match="needs a display"):
        config.inputs_initializer()
