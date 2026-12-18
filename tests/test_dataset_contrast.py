"""Selecting a dataset's declared habitat contrast.

The project's shipped estimand is settlement versus wild, and neither built
deposit can reach it: He 2022 has no settlement arm, Xiang 2026 has no wild
arm. Running either on the default produces a one-armed frame.

The fix must not be "use whatever two levels the deposit happens to carry",
because that lets the dataset choose the research question. So each dataset's
pair is *declared* in config and selected by id, an undeclared id is an error
rather than a fall back, and the reason travels with the pair into the run
record and the report.

These tests pin that behaviour, and in particular pin the refusals.
"""

from __future__ import annotations

import pytest

from sieve.core.config import load_config
from sieve.quantify.matrix import (
    DEFAULT_HABITAT_CONTRAST,
    dataset_contrast,
    habitat_contrast,
)

FILTERS = {
    "habitat_contrast": {"exposed": "settlement", "reference": "wild"},
    "dataset_contrasts": {
        "alpha": {"exposed": "settlement", "reference": "greenspace",
                  "rationale": "no wild arm in this deposit"},
        "beta": {"exposed": "agricultural", "reference": "wild"},
    },
}


# ---------------------------------------------------------------------------
# Selection
# ---------------------------------------------------------------------------

def test_naming_a_dataset_selects_its_declared_pair():
    assert habitat_contrast(FILTERS, "alpha") == ("settlement", "greenspace")
    assert habitat_contrast(FILTERS, "beta") == ("agricultural", "wild")


def test_naming_no_dataset_keeps_the_project_default():
    assert habitat_contrast(FILTERS) == ("settlement", "wild")


def test_the_default_is_untouched_by_the_per_dataset_table():
    """Declaring a dataset's pair must not retarget the project's estimand."""
    assert DEFAULT_HABITAT_CONTRAST == ("settlement", "wild")
    assert habitat_contrast({"dataset_contrasts": FILTERS["dataset_contrasts"]}) == (
        DEFAULT_HABITAT_CONTRAST
    )


def test_the_rationale_travels_with_the_pair():
    exposed, reference, rationale = dataset_contrast(FILTERS, "alpha")
    assert (exposed, reference) == ("settlement", "greenspace")
    assert "no wild arm" in rationale


def test_a_missing_rationale_is_empty_not_an_error():
    """A rationale is strongly wanted, but its absence must not block a run."""
    assert dataset_contrast(FILTERS, "beta")[2] == ""


# ---------------------------------------------------------------------------
# The refusals
# ---------------------------------------------------------------------------

def test_an_undeclared_dataset_is_an_error_not_a_fall_back():
    """Falling back to the default is how a one-armed frame happens."""
    with pytest.raises(ValueError, match="no contrast is declared"):
        habitat_contrast(FILTERS, "gamma")


def test_the_error_lists_what_is_declared():
    with pytest.raises(ValueError, match="alpha, beta"):
        dataset_contrast(FILTERS, "gamma")


def test_an_empty_table_still_refuses_rather_than_defaulting():
    with pytest.raises(ValueError, match="none are declared"):
        dataset_contrast({}, "alpha")


def test_a_half_declared_pair_is_refused():
    filters = {"dataset_contrasts": {"alpha": {"exposed": "settlement"}}}
    with pytest.raises(ValueError, match="both `exposed` and `reference`"):
        dataset_contrast(filters, "alpha")


def test_a_degenerate_pair_is_refused():
    filters = {"dataset_contrasts": {"alpha": {"exposed": "wild",
                                               "reference": "wild"}}}
    with pytest.raises(ValueError, match="two distinct habitat levels"):
        dataset_contrast(filters, "alpha")


# ---------------------------------------------------------------------------
# The gates read the pair rather than assuming one
# ---------------------------------------------------------------------------

def test_the_gates_accept_a_contrast_argument():
    """G4 and G5 used to hard-code settlement/wild, so no deposit could pass."""
    import inspect

    from sieve.qc.gates import evaluate_gates

    assert "contrast" in inspect.signature(evaluate_gates).parameters


def test_the_stop_message_names_the_contrast_that_was_tested():
    from sieve.qc.gates import GateReport
    from sieve.qc.run import _failure_message

    report = GateReport(results=[], on_critical_failure={
        "message": "The primary settlement-versus-wild Bayesian analysis was "
                   "not run because a critical data gate failed.",
    })
    text = _failure_message(report, ("agricultural", "wild"))
    assert "agricultural-versus-wild" in text
    assert "settlement-versus-wild" not in text


# ---------------------------------------------------------------------------
# Guards on the shipped config
# ---------------------------------------------------------------------------

def test_both_built_datasets_have_a_declared_contrast():
    """A built deposit with no declared pair cannot be run at all."""
    filters = load_config("viral_filters")
    declared = filters.get("dataset_contrasts") or {}
    for dataset in ("he2022_game_animals", "wuhan_shenzhen_megacities"):
        assert dataset in declared, f"{dataset} has no declared contrast"


def test_no_declared_pair_is_the_unreachable_default():
    """Each deposit was registered because the default is unreachable for it.

    A declared pair identical to the default would mean the entry is doing
    nothing, and the run it enables would produce the one-armed frame the
    whole mechanism exists to prevent.
    """
    filters = load_config("viral_filters")
    for dataset, entry in (filters.get("dataset_contrasts") or {}).items():
        pair = (entry["exposed"], entry["reference"])
        assert pair != DEFAULT_HABITAT_CONTRAST, (
            f"{dataset} declares the default pair, which it cannot reach"
        )


def test_every_declared_level_is_a_known_habitat():
    from sieve.core.schema import HABITAT_LEVELS

    filters = load_config("viral_filters")
    for dataset, entry in (filters.get("dataset_contrasts") or {}).items():
        for role in ("exposed", "reference"):
            assert entry[role] in HABITAT_LEVELS, (
                f"{dataset}.{role} = {entry[role]!r} is not a habitat level"
            )


def test_every_declared_contrast_states_its_reason():
    """The rationale is copied into the run record, so a result carries it."""
    filters = load_config("viral_filters")
    for dataset, entry in (filters.get("dataset_contrasts") or {}).items():
        assert len(str(entry.get("rationale", "")).strip()) > 40, (
            f"{dataset} declares a contrast with no stated reason"
        )


# ---------------------------------------------------------------------------
# Naming the poles from the frame
# ---------------------------------------------------------------------------
# Three separate places assumed the default pair and labelled their output
# with it: the posterior contrast table, the host-overlap restriction inside
# `reference_population`, and connectivity. A settlement-versus-greenspace run
# produced a table whose rows said "wild". The numbers were right and the
# estimand was misnamed, which is the worse of the two failures.

def _frame(exposed: str, reference: str):
    import pandas as pd

    return pd.DataFrame({
        "library_id": ["a", "b", "c", "d"],
        "habitat": [exposed, exposed, reference, reference],
        "U": [1.0, 1.0, 0.0, 0.0],
    })


def test_the_poles_are_read_off_the_frame():
    from sieve.bayesian.contrast import contrast_levels

    assert contrast_levels(_frame("settlement", "greenspace")) == (
        "settlement", "greenspace")
    assert contrast_levels(_frame("agricultural", "wild")) == (
        "agricultural", "wild")


def test_an_empty_frame_falls_back_to_generic_names():
    import pandas as pd

    from sieve.bayesian.contrast import contrast_levels

    assert contrast_levels(pd.DataFrame()) == ("exposed", "reference")


def test_a_lumped_reference_pole_has_no_single_name():
    """`require_known_habitat=False` puts several levels at U = 0.

    Naming that pole after whichever level sorts first would be a lie, so it
    reports the generic name instead.
    """
    import pandas as pd

    from sieve.bayesian.contrast import contrast_levels

    frame = pd.DataFrame({
        "library_id": ["a", "b", "c"],
        "habitat": ["settlement", "greenspace", "industrial"],
        "U": [1.0, 0.0, 0.0],
    })
    assert contrast_levels(frame) == ("exposed", "reference")


def test_connectivity_defaults_its_habitats_to_the_frames_poles():
    import inspect

    from sieve.connectivity.compute import run_connectivity

    assert inspect.signature(run_connectivity).parameters["habitats"].default is None


def test_overlap_only_restriction_uses_the_frames_own_poles():
    """It required literal settlement/wild columns and emptied everything else.

    An empty frame is reported as "not estimable", so the sensitivity analysis
    that asks whether the contrast rests on a within-species comparison
    silently answered "cannot tell" for both real deposits — each of which
    does have host species at both poles.
    """
    import pandas as pd

    from sieve.quantify.matrix import apply_restriction

    frame = pd.DataFrame({
        "library_id": ["a", "b", "c", "d"],
        "habitat": ["settlement", "greenspace", "settlement", "greenspace"],
        "U": [1.0, 0.0, 1.0, 0.0],
        "host_species": ["Rattus norvegicus", "Rattus norvegicus",
                         "Rattus tanezumi", "Mus musculus"],
        "y": [1, 0, 0, 0],
        "virus_unit": ["v1", "v1", "v1", "v1"],
    })
    kept = apply_restriction(frame, "overlap_only")
    assert not kept.empty
    # Only R. norvegicus is at both poles; the other two sit at one each.
    assert set(kept["host_species"]) == {"Rattus norvegicus"}


def test_overlap_only_still_empties_a_frame_with_no_shared_species():
    import pandas as pd

    from sieve.quantify.matrix import apply_restriction

    frame = pd.DataFrame({
        "library_id": ["a", "b"],
        "habitat": ["settlement", "greenspace"],
        "U": [1.0, 0.0],
        "host_species": ["Rattus norvegicus", "Mus musculus"],
        "y": [1, 0],
        "virus_unit": ["v1", "v1"],
    })
    assert apply_restriction(frame, "overlap_only").empty


# ---------------------------------------------------------------------------
# Gate margins: how far a failing gate is from its own threshold
# ---------------------------------------------------------------------------

def _gate_records():
    """Every stored gate record from the deposits that have been run."""
    import json
    from pathlib import Path

    root = Path(__file__).resolve().parent.parent
    for path in sorted((root / "results").glob("*/qc/qc_gates.json")):
        for gate in json.loads(path.read_text()).get("gates", []):
            yield path.parent.parent.name, gate


def test_a_failing_gate_reports_at_least_one_failing_margin():
    """A gate that stopped the run must be able to say by how much.

    The margin is derived from the same thresholds and metrics the failure
    text is written from, so the two cannot disagree without one of them
    being wrong.
    """
    seen = 0
    for dataset, gate in _gate_records():
        margins = gate.get("margins")
        if margins is None:  # a record written before margins existed
            continue
        seen += 1
        failing = [m for m in margins if not m["passed"]]
        if gate["failures"]:
            assert failing, f"{dataset} {gate['gate_id']} failed with no margin"
        else:
            assert not failing, (
                f"{dataset} {gate['gate_id']} passed but reports a failing margin")
    if seen:
        assert seen >= 7


def test_the_binding_margin_is_the_one_that_misses_by_most():
    from sieve.qc.gates import binding_margin, format_margin

    margins = [
        {"label": "near", "value": 0.29, "bound": 0.30, "direction": "min",
         "kind": "fraction", "passed": False, "shortfall": 0.033},
        {"label": "far", "value": 7.0, "bound": 15.0, "direction": "min",
         "kind": "count", "passed": False, "shortfall": 0.533},
        {"label": "fine", "value": 1.0, "bound": 0.5, "direction": "min",
         "kind": "fraction", "passed": True, "shortfall": 0.0},
    ]
    assert binding_margin(margins)["label"] == "far"
    assert format_margin(margins[0]) == "29% vs 30% floor"
    assert format_margin(margins[1], multiline=True) == "7\nfloor 15"
    assert binding_margin([m for m in margins if m["passed"]]) is None
