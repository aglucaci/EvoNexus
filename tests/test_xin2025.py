"""The Xin et al. 2025 builder, and harmonizing whatever is on disk.

The load-bearing assertion in this file is that 1,240 libraries come out
``unassessable`` rather than ``negative``. The published matrix covers 1,168
of 2,408 libraries and the paper states no exclusion rule; reading the absent
ones as tested-and-absent would add ~95,000 fabricated negatives to a model
whose whole point is to keep that from happening. Nothing in the output would
look wrong afterwards.
"""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd
import pytest

from sieve.core.schema import check_foreign_keys, validate_table
from sieve.harmonize.available import BUILDERS, discover, report_markdown
from sieve.harmonize.xin2025 import (
    DepositError,
    build_xin2025,
    load_deposit,
    parse_matrix,
)

_REPO_ROOT = Path(__file__).resolve().parents[1]

DEPOSIT = Path(os.environ.get(
    "SIEVE_XIN_DEPOSIT",
    str(_REPO_ROOT / "data" / "external" / "xin2025_guangdong"),
))
needs_deposit = pytest.mark.skipif(
    not DEPOSIT.is_dir(),
    reason=f"Xin deposit not present at {DEPOSIT}; set SIEVE_XIN_DEPOSIT",
)



# --- synthetic deposit, so the logic is tested without the real files ------

def _write_deposit(tmp_path: Path, assessed=("L1", "L2"), libs=("L1", "L2", "L3")):
    """A miniature deposit with the same sheet layout as the real one."""
    header = ["Library ID", "Host Taxonomy", "RPM (cox1)", "Animal ID", "Tissue",
              "Longtitude", "Latitude", "Date", "Time-Season", "Region",
              "Original Read Number", "Read Number after QC",
              "Read Number after remove rRNA associated reads",
              "Read Number after remove host-associated reads"]
    rows = [[lib, "Rattus losea", 100.0, f"M2112DBH0{i+1}", "Lung", 111.0, 21.5,
             "2021-12", "2021-Winter", "Maoming", 9e6, 8e6, 7e6, 6e6]
            for i, lib in enumerate(libs)]
    with pd.ExcelWriter(tmp_path / "supplementary_table_2.xlsx") as xl:
        pd.concat([pd.DataFrame([["Supplementary Table 2"], [None]]),
                   pd.DataFrame([header] + rows)], ignore_index=True
                  ).to_excel(xl, index=False, header=False)

    label = ["Species", "Family", "Type", "Positive Rate%", "Library (abundance in RPM)"]
    label += [None] * (len(assessed) - 1)
    ids = [None, None, None, None, *assessed]
    body = [
        ["Virus A", "Coronaviridae", "RNA Virus", 50.0, *([12.0] + [0.0] * (len(assessed) - 1))],
        ["Virus B", "Arteriviridae", "RNA Virus", 0.0, *([0.0] * len(assessed))],
    ]
    with pd.ExcelWriter(tmp_path / "supplementary_table_4.xlsx") as xl:
        pd.DataFrame([["Supplementary Table 4"], [None], label, ids, *body]).to_excel(
            xl, index=False, header=False)
    return tmp_path


def test_absent_libraries_are_unassessable_not_negative(tmp_path):
    """The whole reason this builder exists."""
    built = build_xin2025(_write_deposit(tmp_path))
    det = built["tables"]["detections"]
    states = det["detection"].value_counts().to_dict()
    assert states["unassessable"] == 2          # L3 x 2 pathogens
    assert states.get("negative", 0) == 3       # L1xB, L2xA, L2xB
    assert states.get("positive", 0) == 1       # L1 x A
    absent = det[det["library_id"].str.endswith(":L3")]
    assert absent["y"].isna().all()
    assert (absent["evidence"] == "not_screened").all()


def test_every_site_is_unknown_habitat(tmp_path):
    """Not a parsing gap — the label is unpublished and unrecoverable."""
    built = build_xin2025(_write_deposit(tmp_path))
    assert set(built["tables"]["sites"]["habitat"]) == {"unknown"}
    assert built["diagnostics"]["habitat"]["available"] is False
    assert "same localities" in built["diagnostics"]["habitat"]["reason"]


def test_libraries_are_unpooled(tmp_path):
    built = build_xin2025(_write_deposit(tmp_path))
    hosts = built["tables"]["hosts"]
    assert set(hosts["pool_status"]) == {"individual"}
    assert set(hosts["pool_size"]) == {1.0}


def test_tables_validate(tmp_path):
    built = build_xin2025(_write_deposit(tmp_path))
    for name, df in built["tables"].items():
        assert validate_table(df, name, strict=False) == [], name
    assert check_foreign_keys(built["tables"], strict=False) == []


def test_a_library_only_in_the_matrix_is_refused(tmp_path):
    """Two tables that disagree are a reason to stop, not to reconcile."""
    _write_deposit(tmp_path, assessed=("L1", "L9"))
    with pytest.raises(ValueError, match="no longer agree"):
        build_xin2025(tmp_path)


def test_a_changed_sheet_layout_is_refused(tmp_path):
    """Header offsets are hard-coded; a silent shift would corrupt every row."""
    _write_deposit(tmp_path)
    bad = pd.DataFrame([["Supplementary Table 4"], [None],
                        ["Pathogen", "Family", "Type", "Rate", "Libraries"]])
    with pd.ExcelWriter(tmp_path / "supplementary_table_4.xlsx") as xl:
        bad.to_excel(xl, index=False, header=False)
    with pytest.raises(ValueError, match="layout has changed"):
        build_xin2025(tmp_path)


def test_a_missing_deposit_says_where_to_get_it(tmp_path):
    with pytest.raises(DepositError, match=r"static-content\.springer\.com"):
        load_deposit(tmp_path)


def test_duplicate_pathogen_names_are_refused(tmp_path):
    _write_deposit(tmp_path)
    label = ["Species", "Family", "Type", "Positive Rate%", "Library (abundance in RPM)"]
    frame = pd.DataFrame([
        ["Supplementary Table 4"], [None], label, [None, None, None, None, "L1"],
        ["Virus A", "Coronaviridae", "RNA Virus", 50.0, 1.0],
        ["Virus A", "Coronaviridae", "RNA Virus", 50.0, 2.0],
    ])
    with pytest.raises(ValueError, match="duplicate pathogen names"):
        parse_matrix(frame)


# --- harmonize-available ---------------------------------------------------

def test_discover_finds_nothing_in_an_empty_directory(tmp_path):
    assert discover([tmp_path]) == {}


def test_every_registered_builder_declares_its_contrast_reach():
    """A dataset that cannot reach the contrast must say so in one place."""
    for name, spec in BUILDERS.items():
        assert isinstance(spec["reaches_contrast"], bool), name
        assert spec["note"], name


def test_the_report_names_what_is_inert_for_the_contrast():
    report = {
        "datasets": {
            "a": {"status": "ok", "title": "With habitat", "note": "n",
                  "out_dir": "/tmp/a", "reaches_contrast": True,
                  "summary": {"counts": {"detections_cells": 10}}},
            "b": {"status": "ok", "title": "No habitat", "note": "n",
                  "out_dir": "/tmp/b", "reaches_contrast": False,
                  "summary": {"cells_total": 99, "cells_assessable": 50}},
        },
        "combined": {"rows": {"detections": 109}, "datasets": ["With habitat", "No habitat"],
                     "inert_for_contrast": ["No habitat"], "warning": "W"},
    }
    md = report_markdown(report)
    assert "10 cells" in md and "99 cells, 50 assessable" in md
    assert "reaches the habitat contrast: **no**" in md


def test_the_report_is_honest_when_nothing_was_found():
    md = report_markdown({"datasets": {
        "a": {"status": "not_found", "title": "Nothing"}}, "combined": None})
    assert "No deposit was found" in md


# --- against the real deposit ---------------------------------------------

@needs_deposit
def test_real_deposit_reproduces_the_published_counts():
    built = build_xin2025(DEPOSIT)
    d = built["diagnostics"]
    assert d["libraries_total"] == 2408
    assert d["libraries_assessed"] == 1168
    assert d["libraries_unassessable"] == 1240
    assert d["animals"] == 858
    assert d["pathogens"] == 77
    assert d["cells_positive"] == 1485
    # The signature that the retained set is not selected on the outcome.
    assert d["all_zero_assessed_libraries"] == 197
    for name, df in built["tables"].items():
        assert validate_table(df, name, strict=False) == [], name
    assert check_foreign_keys(built["tables"], strict=False) == []


@needs_deposit
def test_real_deposit_feeds_the_analysis_frame():
    from sieve.core.config import load_config
    from sieve.quantify.matrix import build_analysis_frame

    built = build_xin2025(DEPOSIT)
    tables = dict(built["tables"])
    tables["ecology"] = pd.DataFrame(columns=["site_id"])
    tables["crosswalk"] = pd.DataFrame(columns=["entity", "source_id", "canonical_id"])
    out = build_analysis_frame(tables, load_config("viral_filters"))
    # No habitat means no cells survive the contrast — which is the point, and
    # it must show up as a ledger line rather than as an empty result nobody
    # can explain.
    stages = {row["stage"]: row["cells_remaining"] for row in out["ledger"]}
    assert stages["assessable_only"] == 89936
    assert stages["known_habitat"] == 0
