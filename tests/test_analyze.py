"""The one-command path: build, gate, frame, fit.

Two things matter here beyond "it runs". First, the contrast is resolved
*before* any stage runs, so an undeclared dataset fails in the first second
rather than after a build. Second, a critical QC gate stops the fit — a
wrapper that quietly fitted anyway would turn the pipeline's own stop rule
into a suggestion.
"""

from __future__ import annotations

import pytest

from sieve.analyze import BUILDERS, AnalyzeError, report_lines, run_analysis
from sieve.core.config import load_config


def test_an_unregistered_dataset_is_refused_before_anything_runs():
    with pytest.raises(AnalyzeError, match="no builder is registered"):
        run_analysis("not_a_dataset")


def test_the_refusal_lists_what_is_registered():
    with pytest.raises(AnalyzeError, match="he2022_game_animals"):
        run_analysis("not_a_dataset")


def test_a_missing_deposit_names_the_fetch_command(tmp_path):
    with pytest.raises(AnalyzeError, match="sieve fetch --only"):
        run_analysis("he2022_game_animals", out_dir=tmp_path,
                     deposit_dir=tmp_path / "absent")


def test_every_registered_builder_has_a_declared_contrast():
    """A builder without a contrast cannot be run, and vice versa."""
    declared = load_config("viral_filters").get("dataset_contrasts") or {}
    for dataset in BUILDERS:
        if dataset == "xin2025_guangdong":
            # Registered so the command exists the day the habitat label
            # arrives; it has no contrast yet because it has no habitat arms.
            continue
        assert dataset in declared, f"{dataset} has a builder but no contrast"


def test_every_registered_builder_resolves():
    from sieve.analyze import _load_builder

    for dataset, entry in BUILDERS.items():
        assert callable(_load_builder(entry["builder"])), dataset


def test_the_report_states_the_contrast_and_the_stop():
    result = {
        "dataset": "d", "contrast": "a vs b", "out_dir": "/tmp/x",
        "primary_model_allowed": False, "fitted": False,
        "stages": [{"stage": "qc", "status": "gate_failure"}],
    }
    text = "\n".join(report_lines(result))
    assert "a vs b" in text
    assert "QC STOP" in text


def test_the_report_is_quiet_when_the_gates_pass():
    result = {
        "dataset": "d", "contrast": "a vs b", "out_dir": "/tmp/x",
        "primary_model_allowed": True, "fitted": True,
        "stages": [{"stage": "bayesian", "status": "ok", "engine": "pymc_nuts"}],
    }
    text = "\n".join(report_lines(result))
    assert "QC STOP" not in text
    assert "pymc_nuts" in text


def test_report_is_opt_in():
    """--report adds connectivity, cross-validation and the figures.

    Without it, Figures 3 and 5 are emitted as "not generated" placeholders,
    which reads as a limitation of the data rather than a stage nobody ran.
    """
    import inspect

    from sieve.analyze import run_analysis

    params = inspect.signature(run_analysis).parameters
    assert "report" in params
    assert params["report"].default is False


def test_downstream_writes_validation_not_validate():
    """The report's ArtifactStore reads `validation/`; `validate/` costs Figure 5."""
    import inspect

    from sieve.analyze import _downstream

    source = inspect.getsource(_downstream)
    assert '"validation"' in source
    assert '/ "validate"' not in source
