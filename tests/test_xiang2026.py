"""Tests for the Xiang et al. 2026 Wuhan/Shenzhen builder.

The miniature deposit here is not a copy of the real one. It is the smallest
shape that exercises the three decisions the builder makes which no generic
column mapping would make correctly: restoring the omitted all-zero rows,
refusing to assign a habitat to a pool whose animals disagree, and dropping
the footnote row that would otherwise become a 1,073rd animal.
"""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd
import pytest

from sieve.core.config import load_config
from sieve.core.schema import check_foreign_keys, validate_table
from sieve.harmonize.xiang2026 import (
    DepositError,
    build_xiang2026,
    habitat_category,
    repair_rows_from_registry,
)

_REPO_ROOT = Path(__file__).resolve().parents[1]

#: The real deposit lives outside the repo and may be cleared. Point
#: SIEVE_XIANG_DEPOSIT at a directory holding supplementary_data_1.xlsx,
#: supplementary_data_2.xlsx and OTUtable.xlsx to run the full-scale checks.
REAL_DEPOSIT = os.environ.get(
    "SIEVE_XIANG_DEPOSIT",
    str(_REPO_ROOT / "data" / "external" / "wuhan_shenzhen_megacities"),
)

ANIMAL_COLUMNS = ["Library_ID", "Sample_ID", "GEO_Group", "Collection_Location",
                  "Collection_Year", "Host_Species", "N", "E", "Habitat_type"]
LIBRARY_COLUMNS = ["No.", "Library", "Non-rRNA_reads", "Organ", "Group", "Location",
                   "Year", "Host_species", "Host_order", "Individual_number"]


def _write_with_title(path: Path, title: str, df: pd.DataFrame) -> None:
    """Write a workbook whose real header sits on the second row, as published."""
    pad = [None] * (df.shape[1] - 1)
    out = pd.concat(
        [
            pd.DataFrame([[title, *pad]]),
            pd.DataFrame([list(df.columns)]),
            pd.DataFrame(df.to_numpy()),
        ],
        ignore_index=True,
    )

    out.to_excel(path, index=False, header=False)


def _animal(library, sample, habitat, species="Rattus_norvegicus", lat=30.6, lon=114.3):
    return [library, sample, "WH_G1", "Hongshan", 2021, species, lat, lon, habitat]


@pytest.fixture
def deposit(tmp_path: Path) -> Path:
    """A four-library deposit covering every branch the builder can take."""
    root = tmp_path / "deposit"
    root.mkdir()

    animals = pd.DataFrame(
        [
            _animal("L1", "21WH_01", "Urban_residential_area"),
            _animal("L1", "21WH_02", "Rural_residential_area"),
            # L2 draws from two categories: the exposure is undefined for it.
            _animal("L2", "21WH_03", "Urban_residential_area"),
            _animal("L2", "21WH_04", "Park"),
            _animal("L3", "21WH_05", "Park", species="Rattus_tanezumi"),
            _animal("L4", "21WH_06", "Key_industry"),
            # The published file ends with a footnote, not an animal.
            [
                "#The number before sample ID in column Sample_ID represents the year.",
                None, None, None, None, None, None, None, None,
            ],
        ],
        columns=ANIMAL_COLUMNS,
    )
    _write_with_title(root / "supplementary_data_1.xlsx",
                      "Supplementary data 1. Information of samples.", animals)

    libraries = pd.DataFrame(
        [
            [1, "L1", 3_465_674, "Gut", "WH_G1", "Wuhan", 2021, "Rattus norvegicus", "Rodentia", 2],
            [2, "L2", 4_625_212, "Gut", "WH_G1", "Wuhan", 2021, "Rattus norvegicus", "Rodentia", 2],
            [3, "L3", 1_283_516, "Gut", "WH_G1", "Wuhan", 2021, "Rattus tanezumi", "Rodentia", 1],
            [4, "L4", 2_941_658, "Gut", "WH_G1", "Wuhan", 2022, "Rattus norvegicus", "Rodentia", 1],
        ],
        columns=LIBRARY_COLUMNS,
    )
    _write_with_title(root / "supplementary_data_2.xlsx",
                      "Supplementary data 2. Information of libraries.", libraries)

    # L3 is absent, exactly as the real OTU table omits its 12 empty libraries.
    otu = pd.DataFrame(
        {
            "Pool": ["L1", "L2", "L4"],
            "Orthohantavirus_seoulense": [12.5, 0.0, 0.0],
            "Rodent_astrovirus": [0.0, 3.25, 0.0],
        }
    )
    nested = root / "Additional processed data"
    nested.mkdir()
    otu.to_excel(nested / "OTUtable.xlsx", index=False)
    return root


@pytest.fixture
def registry() -> dict:
    return {"candidates": {"wuhan_shenzhen_megacities": {"repair": {"missing_rows": ["L3"]}}}}


@pytest.fixture
def built(deposit, registry):
    return build_xiang2026(deposit, registry=registry)


# --- the repair -------------------------------------------------------------


def test_missing_libraries_are_restored_as_all_zero_rows(built):
    det = built["tables"]["detections"]
    assert set(det["library_id"]) == {"L1", "L2", "L3", "L4"}
    assert len(det) == 4 * 2

    restored = det[det["library_id"] == "L3"]
    assert len(restored) == 2
    assert set(restored["detection"]) == {"negative"}
    assert (restored["abundance"] == 0).all()
    # Restored cells stay identifiable: a reader must be able to tell which
    # negatives came from the published table and which from the repair.
    assert set(restored["flag"]) == {"restored_all_zero_row"}
    assert built["tables"]["detections"].query("library_id == 'L1'")["flag"].isna().all()


def test_restored_rows_are_negative_not_unassessable(built):
    """All 68 were screened, so a restored row is evidence of absence."""
    det = built["tables"]["detections"]
    assert "unassessable" not in set(det["detection"])
    assert built["diagnostics"]["repair"]["rows_restored"] == 1


def test_builder_refuses_a_deposit_that_already_has_the_missing_rows(deposit):
    """A library the registry calls missing but which is present means the
    deposit changed, and the recorded repair no longer describes it."""
    otu = deposit / "Additional processed data" / "OTUtable.xlsx"
    table = pd.read_excel(otu)
    table.loc[len(table)] = ["L3", 0.0, 0.0]
    table.to_excel(otu, index=False)

    registry = {"candidates": {"wuhan_shenzhen_megacities": {"repair": {"missing_rows": ["L3"]}}}}
    with pytest.raises(ValueError, match="already contains"):
        build_xiang2026(deposit, registry=registry)


def test_shipped_registry_lists_twelve_missing_rows():
    rows = repair_rows_from_registry()
    assert len(rows) == 12
    assert len(set(rows)) == 12
    assert "SZ-Rn-02" in rows and "Wh-Rni-37" in rows


def test_repair_rows_must_come_from_the_registry():
    empty = {"candidates": {"wuhan_shenzhen_megacities": {}}}
    with pytest.raises(ValueError, match=r"repair\.missing_rows"):
        repair_rows_from_registry(empty)


# --- habitat ---------------------------------------------------------------


def test_mixed_habitat_library_becomes_unknown(built):
    sites = built["tables"]["sites"].set_index("site_id")
    assert sites.loc["xiang2026_wuhan_shenzhen:L2", "habitat"] == "unknown"
    # and the verbatim composition is kept, so the decision is auditable
    assert "Park" in sites.loc["xiang2026_wuhan_shenzhen:L2", "habitat_raw"]


def test_pure_libraries_keep_their_category(built):
    sites = built["tables"]["sites"].set_index("site_id")
    assert sites.loc["xiang2026_wuhan_shenzhen:L1", "habitat"] == "settlement"
    assert sites.loc["xiang2026_wuhan_shenzhen:L3", "habitat"] == "greenspace"
    assert sites.loc["xiang2026_wuhan_shenzhen:L4", "habitat"] == "industrial"


def test_a_pool_of_two_settlement_subtypes_is_still_pure(built):
    """Urban and rural residential are both `settlement`: L1 mixes the raw
    values but not the modelled category, so it is not `unknown`."""
    diag = built["diagnostics"]["habitat"]
    assert diag["libraries_habitat_pure"] == 3
    assert diag["libraries_mixed"] == 1
    assert diag["animals_in_mixed_libraries"] == 2


def test_habitat_vocabulary_maps_every_published_level():
    vocab = load_config("metadata_mapping")["vocabularies"]["habitat"]
    expected = {
        "Urban_residential_area": "settlement",
        "Rural_residential_area": "settlement",
        "Market": "settlement",
        "Park": "greenspace",
        "Shrub": "greenspace",
        "Field": "agricultural",
        "Key_industry": "industrial",
        "Industry_area": "industrial",
    }
    for raw, category in expected.items():
        assert habitat_category(raw, vocab) == category, raw


def test_an_ambiguous_habitat_value_raises_rather_than_picking_one():
    vocab = {"settlement": ["village"], "wild": ["forest"]}
    with pytest.raises(ValueError, match="more than one canonical category"):
        habitat_category("forest village", vocab)


def test_unrecognised_habitat_is_unknown_not_a_guess():
    assert habitat_category("rooftop", {"settlement": ["urban"]}) == "unknown"


# --- the rest of the tables -------------------------------------------------


def test_footnote_row_is_not_an_animal(built):
    assert built["diagnostics"]["habitat"]["animals"] == 6
    assert set(built["tables"]["libraries"]["library_id"]) == {"L1", "L2", "L3", "L4"}


def test_depth_and_pool_size_are_carried_through(built):
    lib = built["tables"]["libraries"].set_index("library_id")
    assert lib.loc["L1", "read_depth"] == 3_465_674
    assert lib.loc["L1", "effective_depth"] == 3_465_674
    assert "non-rRNA" in lib.loc["L1", "effective_depth_definition"]

    hosts = built["tables"]["hosts"].set_index("host_id")
    assert hosts.loc["xiang2026_wuhan_shenzhen:L1", "pool_size"] == 2
    assert hosts.loc["xiang2026_wuhan_shenzhen:L3", "pool_size"] == 1
    assert set(hosts["pool_status"]) == {"pool"}
    assert not hosts["mixed_species_pool"].any()


def test_virus_families_are_assigned_only_where_the_name_settles_them(built):
    vir = built["tables"]["viruses"].set_index("virus_id")
    assert vir.loc["Orthohantavirus_seoulense", "virus_family"] == "Hantaviridae"
    assert vir.loc["Rodent_astrovirus", "virus_family"] == "Astroviridae"
    assert vir["eligible"].all()


def test_every_table_validates_against_the_canonical_schema(built):
    problems = {
        name: validate_table(df, name, strict=False)
        for name, df in built["tables"].items()
    }
    assert not {k: v for k, v in problems.items() if v}
    assert not check_foreign_keys(built["tables"], strict=False)


def test_missing_file_fails_loudly(tmp_path):
    (tmp_path / "empty").mkdir()
    with pytest.raises(DepositError, match=r"supplementary_data_1\.xlsx"):
        build_xiang2026(tmp_path / "empty")


def test_missing_directory_fails_loudly(tmp_path):
    with pytest.raises(DepositError, match="does not exist"):
        build_xiang2026(tmp_path / "nope")


def test_diagnostics_name_the_reachable_contrast(built):
    contrast = built["diagnostics"]["contrast"]
    # The shipped default asks for a wild arm this dataset does not have.
    assert contrast["configured_pair"] == ["settlement", "wild"]
    assert contrast["configured_pair_reachable"] is False
    assert "no 'wild' arm" in contrast["note"]
    pairs = {tuple(o["pair"]) for o in contrast["available_pairs"]}
    assert ("settlement", "greenspace") in pairs or ("greenspace", "settlement") in pairs


# --- the real deposit -------------------------------------------------------


real_deposit = pytest.mark.skipif(
    not Path(REAL_DEPOSIT).is_dir(),
    reason=f"deposit not present at {REAL_DEPOSIT}; set SIEVE_XIANG_DEPOSIT",
)


@pytest.fixture(scope="module")
def real_built():
    if not Path(REAL_DEPOSIT).is_dir():
        pytest.skip("deposit not present")
    return build_xiang2026(REAL_DEPOSIT)


@real_deposit
def test_real_deposit_shape(real_built):
    counts = real_built["diagnostics"]["counts"]
    assert counts["libraries"] == 68
    assert counts["viruses"] == 35
    assert counts["detections_cells"] == 2380
    assert counts["detections_positive"] == 129
    assert round(counts["zero_fraction"], 4) == 0.9458
    assert real_built["diagnostics"]["repair"]["rows_published"] == 56
    assert real_built["diagnostics"]["repair"]["rows_restored"] == 12


@real_deposit
def test_real_deposit_habitat(real_built):
    habitat = real_built["diagnostics"]["habitat"]
    assert habitat["animals"] == 1072
    assert habitat["animals_by_category"] == {
        "settlement": 716, "industrial": 182, "greenspace": 150, "agricultural": 24,
    }
    assert habitat["libraries_habitat_pure"] == 45
    assert habitat["libraries_mixed"] == 23
    assert habitat["animals_in_pure_libraries"] == 659
    assert habitat["animals_in_mixed_libraries"] == 413
    assert habitat["pure_libraries_by_category"] == {
        "settlement": 30, "industrial": 8, "greenspace": 7,
    }
    assert habitat["unmapped_habitat_values"] == []


@real_deposit
def test_real_deposit_settlement_vs_greenspace(real_built):
    """37 pure libraries, 36 after gate G5. Not 46 — that figure came from
    lumping industrial estates, parks and fields into one arm."""
    pairs = {tuple(o["pair"]): o for o in real_built["diagnostics"]["contrast"]["available_pairs"]}
    option = pairs.get(("settlement", "greenspace")) or pairs[("greenspace", "settlement")]
    assert option["libraries"] == 37
    assert option["animals"] == 580
    assert option["libraries_after_overlap"] == 36
    assert option["animals_after_overlap"] == 578
    assert option["host_species_in_both_arms"] == ["Rattus norvegicus", "Rattus tanezumi"]


@real_deposit
def test_real_deposit_tables_validate(real_built):
    problems = {
        name: validate_table(df, name, strict=False)
        for name, df in real_built["tables"].items()
    }
    assert not {k: v for k, v in problems.items() if v}
    assert not check_foreign_keys(real_built["tables"], strict=False)


@real_deposit
def test_real_deposit_feeds_the_analysis_frame(real_built):
    """The point of the builder: the tables drop straight into quantify."""
    from sieve.quantify.matrix import build_analysis_frame

    filters = load_config("viral_filters")
    filters["habitat_contrast"] = {"exposed": "settlement", "reference": "greenspace"}
    result = build_analysis_frame(real_built["tables"], filters)
    frame = result["frame"]
    assert not frame.empty
    assert frame["library_id"].nunique() == 37
    assert set(frame["habitat"]) == {"settlement", "greenspace"}
    # The 23 mixed libraries leave through the ordinary unknown-habitat path.
    stages = {row["stage"]: row["cells_remaining"] for row in result["ledger"]}
    assert stages["start"] == 2380
    assert stages["known_habitat"] == 37 * 35
