"""Tests for the He et al. 2022 game-animal builder.

The miniature deposit here is not a copy of the real one. It is the smallest
shape that exercises what this builder does which a generic column mapping
would get wrong: insisting on a depth source the deposit does not publish,
mapping a captivity variable onto habitat without quietly turning a zoo into
a city, and refusing rather than reconciling when the two published tables
stop agreeing.

Most of these tests are about refusals. This deposit's value rests on Tables
S1 and S2 matching exactly and on every library having a depth; a builder
that papered over either would produce tables that look right and are not.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sieve.core.schema import check_foreign_keys, validate_table
from sieve.harmonize.he2022 import (
    BIOPROJECTS,
    DepositError,
    build_he2022,
    collection_year,
    habitat_for,
    load_deposit,
    tissue_group,
)

_REPO_ROOT = Path(__file__).resolve().parents[1]

#: The real deposit lives outside the repo and may be cleared. Point
#: SIEVE_HE_DEPOSIT at a directory holding mmc1.xlsx, mmc2.xlsx and the two
#: SRA RunInfo CSVs to run the full-scale checks.
REAL_DEPOSIT = os.environ.get(
    "SIEVE_HE_DEPOSIT",
    str(_REPO_ROOT / "data" / "external" / "he2022_game_animals"),
)


S1_COLUMNS = ["Library", "species", "Order", "Province", "City", "Sample type",
              "Living condition", "Health condition", "Symptom",
              "Collection date", "Number of animals"]


def _library_row(library, species, living, sample_type="Fecal",
                 date="2020.07.12", n=10, order="Rodentia"):
    return [library, species, order, "Anhui", "Hefei", sample_type, living,
            "Healthy", None, date, n]


def _write_deposit(root: Path, s1: pd.DataFrame, s2: pd.DataFrame,
                   runinfo: pd.DataFrame | None) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    s1.to_excel(root / "mmc1.xlsx", index=False)
    s2.to_excel(root / "mmc2.xlsx", index=False)
    if runinfo is not None:
        runinfo.to_csv(root / f"runinfo_{BIOPROJECTS[0]}.csv", index=False)
    return root


def _matrix(libraries: list[str], viruses: list[tuple[str, str, str]],
            values: list[list[float]]) -> pd.DataFrame:
    """Table S2: three metadata columns then one column per library."""
    frame = pd.DataFrame(viruses, columns=["Viruses", "Taxonomy", "Viral_species"])
    for index, library in enumerate(libraries):
        frame[library] = [row[index] for row in values]
    return frame


LIBRARIES = ["HB-AH-F-1", "HB-AH-F-2", "MC-ZJ-F-1", "MH-NM-F-1"]

VIRUSES = [
    ("RNA_virus", "Picornaviridae", "Marmot_enterovirus"),
    ("RNA_virus", "Coronaviridae", "Bat_coronavirus_HKU8"),
    ("DNA_virus", "Parvoviridae", "Bamboo_rat_chapparvovirus"),
]

#: Library 2 is all-zero and virus 3 is all-zero, so both margins carry a
#: zero exactly as the real deposit does.
VALUES = [
    [25.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 44.0, 12.0],
    [0.0, 0.0, 0.0, 0.0],
]


@pytest.fixture
def s1() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _library_row("HB-AH-F-1", "Hystrix brachyura", "Breeding"),
            _library_row("HB-AH-F-2", "Hystrix brachyura", "Wild"),
            _library_row("MC-ZJ-F-1", "Myocastor coypus", "Zoo"),
            _library_row("MH-NM-F-1", "Marmota himalayana", "Wild",
                         sample_type="Mixed organs", date="2019", n=None),
        ],
        columns=S1_COLUMNS,
    )


@pytest.fixture
def s2() -> pd.DataFrame:
    return _matrix(LIBRARIES, VIRUSES, VALUES)


@pytest.fixture
def runinfo() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "Run": [f"SRR{i}" for i in range(1, len(LIBRARIES) + 1)],
            "LibraryName": LIBRARIES,
            "spots": [1_000_000, 2_000_000, 3_000_000, 4_000_000],
        }
    )


@pytest.fixture
def deposit(tmp_path: Path, s1, s2, runinfo) -> Path:
    return _write_deposit(tmp_path / "deposit", s1, s2, runinfo)


# ---------------------------------------------------------------------------
# The happy path
# ---------------------------------------------------------------------------


def test_the_deposit_builds_five_populated_tables(deposit):
    tables = build_he2022(deposit)["tables"]
    assert len(tables["libraries"]) == 4
    assert len(tables["viruses"]) == 3
    assert len(tables["detections"]) == 12


def test_every_table_validates_and_the_keys_join(deposit):
    tables = build_he2022(deposit)["tables"]
    for name, frame in tables.items():
        assert validate_table(frame, name, strict=False) == [], name
    assert check_foreign_keys(tables, strict=False) == []


def test_no_cell_is_unassessable(deposit):
    """All 239 libraries were screened, and the floor is declared."""
    detections = build_he2022(deposit)["tables"]["detections"]
    assert set(detections["detection"]) == {"positive", "negative"}
    assert detections["y"].notna().all()


def test_y_mirrors_the_detection_column(deposit):
    detections = build_he2022(deposit)["tables"]["detections"]
    positive = detections["detection"] == "positive"
    assert (detections.loc[positive, "y"] == 1.0).all()
    assert (detections.loc[~positive, "y"] == 0.0).all()


def test_depth_comes_from_runinfo(deposit):
    libraries = build_he2022(deposit)["tables"]["libraries"]
    depths = dict(zip(libraries["library_id"], libraries["effective_depth"]))
    assert depths["HB-AH-F-1"] == 1_000_000
    assert depths["MH-NM-F-1"] == 4_000_000
    assert libraries["effective_depth"].gt(0).all()


def test_the_virus_family_is_taken_from_the_taxonomy_column(deposit):
    viruses = build_he2022(deposit)["tables"]["viruses"].set_index("virus_id")
    assert viruses.loc["Marmot_enterovirus", "virus_family"] == "Picornaviridae"
    assert viruses.loc["Bat_coronavirus_HKU8", "virus_family"] == "Coronaviridae"


def test_a_missing_pool_size_stays_missing(deposit):
    """26 real libraries have no animal count; NaN is the honest value."""
    hosts = build_he2022(deposit)["tables"]["hosts"].set_index("host_id")
    assert np.isnan(hosts.loc["he2022_game_animals:MH-NM-F-1", "pool_size"])


def test_both_margins_carry_a_zero(deposit):
    """The signature that separates real zeros from a detections-only table."""
    diagnostics = build_he2022(deposit)["diagnostics"]["selection_on_outcome"]
    assert diagnostics["all_zero_libraries"] == 1
    assert diagnostics["all_zero_viruses"] == 1
    assert diagnostics["verdict"] == "not selection on the outcome"


def test_a_one_sided_matrix_is_flagged(tmp_path, s1, runinfo):
    """Every library positive for something is the shape of selection bias."""
    values = [[25.0, 3.0, 0.0, 0.0], [0.0, 0.0, 44.0, 12.0], [1.0, 1.0, 1.0, 1.0]]
    deposit = _write_deposit(
        tmp_path / "d", s1, _matrix(LIBRARIES, VIRUSES, values), runinfo
    )
    verdict = build_he2022(deposit)["diagnostics"]["selection_on_outcome"]["verdict"]
    assert verdict.startswith("CHECK")


# ---------------------------------------------------------------------------
# Habitat, and what a zoo is
# ---------------------------------------------------------------------------


def test_breeding_is_agricultural_and_wild_is_wild():
    assert habitat_for("Breeding") == "agricultural"
    assert habitat_for("Wild") == "wild"


def test_a_zoo_is_unknown_by_default():
    """A zoo enclosure is not a city: it must not join the settlement arm
    unless the caller says so deliberately."""
    assert habitat_for("Zoo") == "unknown"


def test_the_zoo_mapping_is_the_callers_to_change():
    assert habitat_for("Zoo", zoo_habitat="settlement") == "settlement"


def test_the_zoo_switch_reaches_the_sites_table(deposit):
    default = build_he2022(deposit)["tables"]["sites"]
    assert default["habitat"].value_counts()["unknown"] == 1

    switched = build_he2022(deposit, zoo_habitat="settlement")["tables"]["sites"]
    assert "unknown" not in set(switched["habitat"])
    assert switched["habitat"].value_counts()["settlement"] == 1


def test_the_diagnostics_record_which_way_the_zoo_went(deposit):
    diagnostics = build_he2022(deposit, zoo_habitat="settlement")["diagnostics"]
    assert diagnostics["habitat"]["zoo_habitat"] == "settlement"
    assert diagnostics["habitat"]["mapping"]["Zoo"] == "settlement"


def test_an_unrecognised_living_condition_is_unknown_not_a_guess():
    assert habitat_for("Semi-captive") == "unknown"
    assert habitat_for(None) == "unknown"


def test_the_habitat_raw_column_keeps_the_published_word(deposit):
    sites = build_he2022(deposit)["tables"]["sites"]
    assert set(sites["habitat_raw"]) == {"Breeding", "Wild", "Zoo"}


# ---------------------------------------------------------------------------
# Refusals
# ---------------------------------------------------------------------------


def test_a_deposit_without_runinfo_is_refused(tmp_path, s1, s2):
    """RPM without its denominator would silently empty the analysis frame."""
    deposit = _write_deposit(tmp_path / "d", s1, s2, None)
    with pytest.raises(DepositError, match="RunInfo"):
        load_deposit(deposit)


def test_the_refusal_names_the_commands_that_fix_it(tmp_path, s1, s2):
    deposit = _write_deposit(tmp_path / "d", s1, s2, None)
    with pytest.raises(DepositError) as excinfo:
        load_deposit(deposit)
    for project in BIOPROJECTS:
        assert project in str(excinfo.value)


def test_partial_runinfo_is_refused(tmp_path, s1, s2):
    """A half-downloaded RunInfo would give some libraries a depth and drop
    the rest downstream without a word."""
    partial = pd.DataFrame(
        {"Run": ["SRR1"], "LibraryName": [LIBRARIES[0]], "spots": [1_000_000]}
    )
    deposit = _write_deposit(tmp_path / "d", s1, s2, partial)
    with pytest.raises(ValueError, match="no SRA RunInfo row"):
        build_he2022(deposit)


def test_a_runinfo_that_is_not_runinfo_is_refused(tmp_path, s1, s2):
    wrong = pd.DataFrame({"sample": ["a"], "reads": [1]})
    deposit = _write_deposit(tmp_path / "d", s1, s2, wrong)
    with pytest.raises(DepositError, match="not SRA RunInfo"):
        load_deposit(deposit)


def test_disagreeing_library_sets_are_refused(tmp_path, s1, runinfo):
    renamed = list(LIBRARIES)
    renamed[2] = "MC-ZJ-F-9"
    deposit = _write_deposit(
        tmp_path / "d", s1, _matrix(renamed, VIRUSES, VALUES), runinfo
    )
    with pytest.raises(ValueError, match="no longer agree"):
        build_he2022(deposit)


def test_duplicate_viral_species_names_are_refused(tmp_path, s1, runinfo):
    viruses = list(VIRUSES)
    viruses[1] = ("RNA_virus", "Coronaviridae", "Marmot_enterovirus")
    deposit = _write_deposit(
        tmp_path / "d", s1, _matrix(LIBRARIES, viruses, VALUES), runinfo
    )
    with pytest.raises(ValueError, match="repeats viral species names"):
        build_he2022(deposit)


def test_a_changed_table_s2_header_is_refused(tmp_path, s1, runinfo):
    matrix = _matrix(LIBRARIES, VIRUSES, VALUES)
    matrix = matrix.rename(columns={"Viral_species": "Species"})
    deposit = _write_deposit(tmp_path / "d", s1, matrix, runinfo)
    with pytest.raises(ValueError, match="layout has changed"):
        build_he2022(deposit)


def test_duplicate_library_identifiers_are_refused(tmp_path, s2, runinfo):
    rows = [
        _library_row("HB-AH-F-1", "Hystrix brachyura", "Breeding"),
        _library_row("HB-AH-F-1", "Hystrix brachyura", "Wild"),
        _library_row("MC-ZJ-F-1", "Myocastor coypus", "Zoo"),
        _library_row("MH-NM-F-1", "Marmota himalayana", "Wild"),
    ]
    deposit = _write_deposit(
        tmp_path / "d", pd.DataFrame(rows, columns=S1_COLUMNS), s2, runinfo
    )
    with pytest.raises(ValueError, match="repeats library identifiers"):
        build_he2022(deposit)


def test_a_missing_spreadsheet_names_the_cdn(tmp_path):
    (tmp_path / "empty").mkdir()
    with pytest.raises(DepositError, match=r"ars\.els-cdn\.com"):
        load_deposit(tmp_path / "empty")


def test_a_directory_that_is_not_one_is_refused(tmp_path):
    with pytest.raises(DepositError, match="not a directory"):
        load_deposit(tmp_path / "nowhere")


# ---------------------------------------------------------------------------
# Prose fields the deposit writes inconsistently
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "value,expected",
    [
        ("2020.07.12", 2020.0),
        ("2019", 2019.0),
        (2019, 2019.0),
        (2019.0, 2019.0),
        ("2020/06/26", 2020.0),
        ("", float("nan")),
        (None, float("nan")),
        ("undated", float("nan")),
    ],
)
def test_collection_year_across_the_deposits_date_formats(value, expected):
    result = collection_year(value)
    if np.isnan(expected):
        assert np.isnan(result)
    else:
        assert result == expected


@pytest.mark.parametrize(
    "sample_type,expected",
    [
        ("Fecal", "gut"),
        ("Anal swab", "gut"),
        ("Anal swab ", "gut"),          # the deposit has trailing spaces
        ("Lung", "respiratory"),
        ("Throat swab", "respiratory"),
        ("Mixed organs", "other_organ"),
        ("Mixed organs：Heart, Kidney", "other_organ"),
        ("Spleen", "other_organ"),
        ("", "unknown"),
    ],
)
def test_tissue_group(sample_type, expected):
    assert tissue_group(sample_type) == expected


def test_a_sample_spanning_two_sites_is_mixed_not_averaged():
    """'Nasal swab + Anal swab' is 15 of the real libraries; calling it either
    gut or respiratory would make the grouping meaningless."""
    assert tissue_group("Nasal swab + Anal swab") == "mixed"
    assert tissue_group("Throat swab + Nasal swab + Anal swab + fecal") == "mixed"


# ---------------------------------------------------------------------------
# The real deposit
# ---------------------------------------------------------------------------


real_deposit = pytest.mark.skipif(
    not Path(REAL_DEPOSIT).is_dir(),
    reason=f"deposit not present at {REAL_DEPOSIT}; set SIEVE_HE_DEPOSIT",
)


@pytest.fixture(scope="module")
def real_built():
    if not Path(REAL_DEPOSIT).is_dir():
        pytest.skip("deposit not present")
    return build_he2022(REAL_DEPOSIT)


@real_deposit
def test_real_deposit_counts(real_built):
    counts = real_built["diagnostics"]["counts"]
    assert counts["libraries"] == 239
    assert counts["viruses"] == 102
    assert counts["detections_cells"] == 24378
    assert counts["detections_unassessable"] == 0
    assert counts["animals"] == 1941
    assert counts["host_species"] == 18
    assert counts["pool_size_missing"] == 26
    assert round(counts["zero_fraction"], 4) == 0.991


@real_deposit
def test_real_deposit_margins(real_built):
    selection = real_built["diagnostics"]["selection_on_outcome"]
    assert selection["all_zero_libraries"] == 125
    assert selection["all_zero_viruses"] == 19


@real_deposit
def test_real_deposit_habitat_counts(real_built):
    counts = real_built["diagnostics"]["habitat"]["counts"]
    assert counts == {"agricultural": 175, "unknown": 33, "wild": 31}


@real_deposit
def test_real_deposit_does_not_reach_the_declared_contrast(real_built):
    """Its axis is captivity. Reporting otherwise would let the dataset
    choose the research question."""
    contrast = real_built["diagnostics"]["contrast"]
    assert contrast["declared_contrast_reachable"] is False
    pair = contrast["pairs"]["agricultural_vs_wild"]
    assert pair["libraries_total"] == 206
    assert pair["libraries_after_overlap_gate"] == 99
    assert len(pair["shared_host_species"]) == 7


@real_deposit
def test_real_deposit_tables_validate(real_built):
    tables = real_built["tables"]
    for name, frame in tables.items():
        assert validate_table(frame, name, strict=False) == [], name
    assert check_foreign_keys(tables, strict=False) == []
