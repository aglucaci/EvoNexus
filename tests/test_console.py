"""The console: banner, colour, and the stream contract.

The contract that matters: **the result is JSON on stdout and nothing else.**
Everything decorative goes to stderr, so `sieve ... | jq` works no matter how
much ornament is added later.
"""

from __future__ import annotations

import json
import typing

import pytest

from sieve.core import console


@pytest.fixture(autouse=True)
def _reset():
    console.configure(color=None, verbose=False, quiet=False)
    yield
    console.configure(color=None, verbose=False, quiet=False)


def test_result_goes_to_stdout_as_json(capsys):
    console.result({"status": "ok", "n": 3})
    captured = capsys.readouterr()
    assert json.loads(captured.out) == {"status": "ok", "n": 3}
    assert captured.err == ""


def test_banner_goes_to_stderr_only(capsys):
    console.banner("analyze", {"dataset": "d"})
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "Sieve" in captured.err or "___" in captured.err
    assert "analyze" in captured.err


def test_progress_goes_to_stderr(capsys):
    console.step("building")
    console.warn("a warning")
    console.gate_fail("G5 failed")
    console.error("an error")
    captured = capsys.readouterr()
    assert captured.out == ""
    for text in ("building", "a warning", "G5 failed", "an error"):
        assert text in captured.err


def test_quiet_silences_stderr_but_not_the_result(capsys):
    console.configure(quiet=True)
    console.banner("analyze", {"dataset": "d"})
    console.step("building")
    console.warn("w")
    console.result({"status": "ok"})
    captured = capsys.readouterr()
    assert captured.err == ""
    assert json.loads(captured.out) == {"status": "ok"}


def test_detail_is_only_shown_when_verbose(capsys):
    console.detail("hidden")
    assert "hidden" not in capsys.readouterr().err
    console.configure(verbose=True)
    console.detail("shown")
    assert "shown" in capsys.readouterr().err


def test_no_color_emits_no_ansi(capsys):
    console.configure(color=False)
    console.error("plain")
    assert "\033[" not in capsys.readouterr().err


def test_color_emits_ansi_when_forced(capsys):
    console.configure(color=True)
    console.error("painted")
    assert "\033[" in capsys.readouterr().err


def test_no_color_env_is_honoured(monkeypatch, capsys):
    monkeypatch.setenv("NO_COLOR", "1")
    console.configure(color=None)
    console.error("plain")
    assert "\033[" not in capsys.readouterr().err


def test_describe_inputs_marks_a_missing_input_path(tmp_path):
    class Args:
        dataset = "d"
        processed_dir = str(tmp_path / "absent")
        out_dir = str(tmp_path / "also-absent")

    inputs = console.describe_inputs(Args())
    assert "(missing)" in inputs["processed_dir"]
    # An output directory that does not exist yet is the normal case.
    assert "(missing)" not in inputs["out_dir"]


def test_describe_inputs_skips_unset_values():
    class Args:
        dataset = "d"
        frame = None
        models: typing.ClassVar[list[str]] = []
        verbose = False

    assert console.describe_inputs(Args()) == {"dataset": "d"}


def test_global_flags_work_on_both_sides_of_the_subcommand():
    """`sieve -v qc ...` and `sieve qc -v ...` must both parse.

    argparse would otherwise let the subparser's default overwrite a value
    given before the subcommand; the parent parser uses SUPPRESS to prevent it.
    """
    from sieve.cli import build_parser

    parser = build_parser()
    args = ["--processed-dir", "p", "--out-dir", "o"]
    before = parser.parse_args(["--verbose", "qc", *args])
    after = parser.parse_args(["qc", *args, "--verbose"])
    assert before.verbose is True
    assert after.verbose is True


def test_a_flag_before_the_subcommand_is_not_overwritten():
    from sieve.cli import build_parser

    parser = build_parser()
    parsed = parser.parse_args(["--quiet", "qc", "--processed-dir", "p",
                                "--out-dir", "o"])
    assert parsed.quiet is True
