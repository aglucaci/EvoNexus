"""The analysis frame must refuse to call a one-armed contrast estimable.

A frame can survive every filter, be large, and still carry libraries from
one pole of the contrast only. The model then fits perfectly well: `U` is
constant, the habitat coefficient is identified by nothing, and the posterior
reports whatever the prior said. Nothing further down the pipeline notices,
because nothing further down looks.

Both real tier-1 datasets hit this under the shipped default contrast
(settlement vs wild). Xiang has no wild arm; He has no settlement arm once
zoos are `unknown`. Before the guard, both returned `status: "ok"`.
"""

from __future__ import annotations

import copy

import pandas as pd
import pytest

from sieve.core.config import load_config
from sieve.quantify.matrix import build_analysis_frame


@pytest.fixture
def filters():
    return load_config("viral_filters")


def _retarget(filters, exposed, reference):
    out = copy.deepcopy(filters)
    out["habitat_contrast"] = {"exposed": exposed, "reference": reference}
    return out


def _flatten_habitat(tables, habitat):
    """Force every site in a canonical set onto one habitat level."""
    out = {name: frame.copy() for name, frame in tables.items()}
    out["sites"]["habitat"] = habitat
    return out


# ---------------------------------------------------------------------------
# The guard fires
# ---------------------------------------------------------------------------


def test_a_one_armed_frame_is_not_ok(tables, filters):
    """Every site exposed, none reference: large frame, no contrast."""
    exposed = filters["habitat_contrast"]["exposed"]
    built = build_analysis_frame(
        _flatten_habitat(tables, exposed), filters, require_known_habitat=False
    )
    assert built["status"] == "single_arm"
    assert built["summary"]["n_cells"] > 0, "the frame itself is fine"
    assert built["summary"]["n_libraries_reference"] == 0


def test_the_guard_names_the_empty_pole(tables, filters):
    exposed = filters["habitat_contrast"]["exposed"]
    reference = filters["habitat_contrast"]["reference"]
    built = build_analysis_frame(
        _flatten_habitat(tables, exposed), filters, require_known_habitat=False
    )
    assert built["summary"]["empty_poles"] == [f"reference ({reference})"]


def test_the_missing_pole_reaches_the_ledger(tables, filters):
    """The ledger is what a reader scans; silence there is the real failure."""
    exposed = filters["habitat_contrast"]["exposed"]
    built = build_analysis_frame(
        _flatten_habitat(tables, exposed), filters, require_known_habitat=False
    )
    stages = {row["stage"]: row for row in built["ledger"]}
    assert "single_arm" in stages
    assert "NOT ESTIMABLE" in stages["single_arm"]["reason"]


def test_the_other_direction_is_caught_too(tables, filters):
    reference = filters["habitat_contrast"]["reference"]
    exposed = filters["habitat_contrast"]["exposed"]
    built = build_analysis_frame(
        _flatten_habitat(tables, reference), filters, require_known_habitat=False
    )
    assert built["status"] == "single_arm"
    assert built["summary"]["empty_poles"] == [f"exposed ({exposed})"]
    assert built["summary"]["n_libraries_exposed"] == 0


def _half_and_half(tables, first, second):
    out = {name: frame.copy() for name, frame in tables.items()}
    out["sites"]["habitat"] = second
    half = len(out["sites"]) // 2
    out["sites"].iloc[:half, out["sites"].columns.get_loc("habitat")] = first
    return out


def test_a_third_habitat_does_not_rescue_a_missing_pole(tables, filters):
    """`industrial` is not `wild`, however much data it carries.

    This is the default path, where the frame is restricted to the two named
    levels. The industrial libraries are dropped at `known_habitat` and the
    reference pole stays empty.
    """
    exposed = filters["habitat_contrast"]["exposed"]
    built = build_analysis_frame(
        _half_and_half(tables, exposed, "industrial"),
        filters,
        require_known_habitat=True,
    )
    assert built["status"] == "single_arm"
    assert built["summary"]["n_libraries_reference"] == 0


def test_without_require_known_habitat_a_third_level_joins_the_reference_pole(
    tables, filters
):
    """Recorded deliberately, because it is easy to meet by accident.

    `require_known_habitat=False` codes `U = (habitat == exposed)`, so every
    level that is not the exposed one becomes reference — including levels
    that are not the declared reference. The guard is satisfied and the
    status is `ok`, which is correct for what the caller asked for, but the
    reference pole is then "not settlement" rather than "wild". That is a
    modelling decision and belongs to the caller, not to this function.
    """
    exposed = filters["habitat_contrast"]["exposed"]
    built = build_analysis_frame(
        _half_and_half(tables, exposed, "industrial"),
        filters,
        require_known_habitat=False,
    )
    assert built["status"] == "ok"
    assert built["summary"]["n_libraries_reference"] > 0
    habitats = set(built["frame"].loc[built["frame"]["U"] == 0.0, "habitat"])
    assert habitats == {"industrial"}, (
        "the reference pole is made of industrial libraries, not wild ones"
    )


# ---------------------------------------------------------------------------
# The guard stays quiet when it should
# ---------------------------------------------------------------------------


def test_a_two_armed_frame_is_still_ok(analysis_frame):
    """The ordinary case must not regress into a warning."""
    assert analysis_frame["status"] == "ok"
    assert analysis_frame["summary"]["empty_poles"] == []
    assert analysis_frame["summary"]["n_libraries_exposed"] > 0
    assert analysis_frame["summary"]["n_libraries_reference"] > 0


def test_the_pole_counts_sum_to_the_library_count(analysis_frame):
    summary = analysis_frame["summary"]
    assert (summary["n_libraries_exposed"] + summary["n_libraries_reference"]
            == summary["n_libraries"])


def test_the_summary_records_which_contrast_was_applied(analysis_frame, filters):
    assert analysis_frame["summary"]["contrast"] == {
        "exposed": filters["habitat_contrast"]["exposed"],
        "reference": filters["habitat_contrast"]["reference"],
    }


def test_retargeting_the_contrast_can_restore_both_poles(tables, filters):
    """What `--habitat-contrast` is for: the data has arms, just not those."""
    sites = tables["sites"].copy()
    habitats = list(sites["habitat"].unique())
    if len(habitats) < 2:
        pytest.skip("the synthetic fixture has only one habitat level")

    retargeted = _retarget(filters, habitats[0], habitats[1])
    built = build_analysis_frame(tables, retargeted)
    if built["summary"]:
        assert built["status"] == "ok"
        assert built["summary"]["empty_poles"] == []


# ---------------------------------------------------------------------------
# An empty frame is a different failure and keeps its own status
# ---------------------------------------------------------------------------


def test_an_empty_frame_is_not_reported_as_single_arm(tables, filters):
    """`empty_after_filters` already says what happened; don't overwrite it."""
    emptied = {name: frame.copy() for name, frame in tables.items()}
    emptied["sites"]["habitat"] = "unknown"
    built = build_analysis_frame(emptied, filters, require_known_habitat=True)
    assert built["status"] == "empty_after_filters"


def test_empty_input_keeps_its_own_status(filters):
    built = build_analysis_frame(
        {name: pd.DataFrame() for name in
         ("sites", "hosts", "libraries", "viruses", "detections")},
        filters,
    )
    assert built["status"] == "empty_input"
