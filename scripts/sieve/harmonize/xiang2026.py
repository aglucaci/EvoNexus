"""Build the canonical tables from the Xiang et al. 2026 Wuhan/Shenzhen deposit.

*Metatranscriptomics reveals urbanization-driven divergence in rodent viromes
and zoonotic risks in Chinese megacities*, Communications Biology 9:1030,
DOI 10.1038/s42003-026-10711-0.

This deposit gets its own builder rather than going through
``sieve.harmonize.canonical`` because two of its properties are specific to it
and would be lost, or silently mishandled, by a generic column mapping:

**The published matrix is incomplete, and the repair is a citation.**
``OTUtable.xlsx`` holds 56 rows — exactly the 56 libraries that had at least
one detection. The 12 libraries with none are absent, which would make every
zero in it conditional on the response the model estimates. The paper closes
the gap in its own words:

    "Among the 68 libraries analyzed, 56 libraries contained
    vertebrate-associated viruses."

and separately reports that no vertebrate-associated viruses were detected in
any *Rattus nitidus* library — a tested-and-absent claim. The Methods run the
pipeline "For each library", state that "No rarefaction or subsampling was
performed ... to equalize sequencing depth across different libraries", and
describe no exclusion rule of any kind. All 68 were therefore screened, so
nothing here is ``unassessable``: the 12 missing rows are true all-zero rows
and are restored as such. The library IDs come from
``config/screening_candidates.yaml`` so that the registry stays the single
source of truth and the repair cannot drift from its justification.

**Habitat is defined per animal, but the detections are pooled.**
Libraries pool up to 24 animals by species x geographic origin x year.
Habitat was never a pooling key, so 23 of the 68 libraries draw their animals
from more than one habitat category. For those the exposure is undefined at
the unit the response lives on, and that is not a rounding problem: assigning
a majority habitat would attach a label to a library whose animals partly
contradict it, inventing exposure certainty the design never had. Mixed
libraries therefore take habitat ``unknown``, which the quantify step excludes
from the primary contrast through the ordinary path for unknown habitat. No
averaging, no majority vote, no weighting.

The site is the pool's catchment, one per library. The deposit does carry
finer geography — 473 distinct coordinate pairs, 465 of them habitat-pure —
but no detection is reported at that resolution, so modelling at it would
imply a response that does not exist. The coordinate detail is recorded in
diagnostics instead, because it is what would make a future unpooled release
of this dataset worth asking for.
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from sieve.core.config import load_config
from sieve.core.io import read_excel

# Reused rather than reimplemented: lineage eligibility must be decided by the
# same rules here as for every other source, or two datasets in one model would
# be filtered against different panels.
from sieve.harmonize.canonical import _build_viruses as _build_viruses_table

DATASET_ID = "xiang2026_wuhan_shenzhen"
REGISTRY_KEY = "wuhan_shenzhen_megacities"

#: Files the builder needs, by the name they carry in the deposit.
ANIMALS_FILE = "supplementary_data_1.xlsx"
LIBRARIES_FILE = "supplementary_data_2.xlsx"
OTU_FILE = "OTUtable.xlsx"

#: Both supplementary workbooks carry a title line above the header row.
_HEADER_ROW = 1

#: Family assignments for the 35 published lineage names. Every one is taken
#: from an unambiguous genus or species name in the label itself; a name that
#: did not settle its family would be left blank rather than guessed, because
#: an invented family silently changes lineage eligibility.
_FAMILY_BY_TOKEN: tuple[tuple[str, str], ...] = (
    ("coronavirus", "Coronaviridae"),
    ("betacoronavirus", "Coronaviridae"),
    ("astrovirus", "Astroviridae"),
    ("cardiovirus", "Picornaviridae"),
    ("kobuvirus", "Picornaviridae"),
    ("dependoparvovirus", "Parvoviridae"),
    ("orthohantavirus", "Hantaviridae"),
    ("jeilongvirus", "Paramyxoviridae"),
    ("mammarenavirus", "Arenaviridae"),
    ("adenovirus", "Adenoviridae"),
    ("paslahepevirus", "Hepeviridae"),
    ("rocahepevirus", "Hepeviridae"),
    ("pestivirus", "Flaviviridae"),
    ("picobirnavirus", "Picobirnaviridae"),
    ("orthopicobirnavirus", "Picobirnaviridae"),
    ("rotavirus", "Sedoreoviridae"),
    ("norovirus", "Caliciviridae"),
)


class DepositError(FileNotFoundError):
    """Raised when the deposit directory does not hold what the builder needs."""


def _normalize(text: Any) -> str:
    """Lower-case, strip punctuation, collapse whitespace."""
    return re.sub(r"[^a-z]+", " ", str(text).lower()).strip()


def habitat_category(raw: Any, vocabulary: dict[str, Sequence[str]]) -> str:
    """Map one verbatim habitat value onto the canonical vocabulary.

    Matching is on whole words, so ``shrub`` does not match ``scrub``. A value
    that matches two categories raises rather than taking the first: a habitat
    term the vocabulary cannot place unambiguously is a configuration problem
    that must be seen, not resolved by iteration order.
    """
    text = _normalize(raw)
    if not text:
        return "unknown"
    hits: set[str] = set()
    for category, tokens in (vocabulary or {}).items():
        for token in tokens or ():
            needle = _normalize(token)
            if needle and re.search(rf"\b{re.escape(needle)}\b", text):
                hits.add(str(category))
    if len(hits) == 1:
        return hits.pop()
    if len(hits) > 1:
        raise ValueError(
            f"habitat value {raw!r} matches more than one canonical category "
            f"({sorted(hits)}); fix the vocabulary in config/metadata_mapping.yaml "
            "rather than letting the order of the file decide"
        )
    return "unknown"


def _find(deposit: Path, filename: str) -> Path:
    """Locate one deposit file, searching nested directories.

    The archive expands to a nested tree whose top folder carries a build date,
    so the OTU table is not at a fixed depth. Nothing is bundled with Sieve as
    a fallback: a missing file must fail loudly, because silently modelling a
    stale copy is worse than not running.
    """
    direct = deposit / filename
    if direct.is_file():
        return direct
    matches = sorted(p for p in deposit.rglob(filename) if p.is_file())
    if not matches:
        raise DepositError(
            f"{filename} not found under {deposit}. Retrieve the deposit with "
            "`sieve scan`, or download the Figshare archive (10.6084/m9.figshare.32902577) "
            "and expand it with `unar`; 7z writes every member as zero bytes."
        )
    if len(matches) > 1:
        raise DepositError(
            f"{filename} is ambiguous under {deposit}: {[str(m) for m in matches]}. "
            "Point the builder at one copy of the deposit."
        )
    return matches[0]


def load_deposit(deposit_dir: str | Path) -> dict[str, pd.DataFrame]:
    """Read the three tables the builder needs, with the footnote row dropped."""
    deposit = Path(deposit_dir)
    if not deposit.is_dir():
        raise DepositError(f"deposit directory {deposit} does not exist")

    animals = read_excel(_find(deposit, ANIMALS_FILE), header=_HEADER_ROW)
    # The last row of supplementary data 1 is a footnote about the Sample_ID
    # convention, not an animal. Requiring Sample_ID is what makes the animal
    # count 1,072 and agree with the paper.
    animals = animals[animals["Sample_ID"].notna()].copy()

    libraries = read_excel(_find(deposit, LIBRARIES_FILE), header=_HEADER_ROW)
    libraries = libraries[libraries["Library"].notna()].copy()

    otu = read_excel(_find(deposit, OTU_FILE))
    return {"animals": animals, "libraries": libraries, "otu": otu}


def repair_rows_from_registry(registry: dict[str, Any] | None = None) -> list[str]:
    """The library IDs the published OTU table omits, from the registry."""
    cfg = registry if registry is not None else load_config("screening_candidates")
    entry = (cfg.get("candidates") or {}).get(REGISTRY_KEY) or {}
    repair = entry.get("repair") or {}
    rows = [str(r).strip() for r in (repair.get("missing_rows") or [])]
    if not rows:
        raise ValueError(
            f"config/screening_candidates.yaml: {REGISTRY_KEY} has no "
            "repair.missing_rows; the repair cannot be applied from a literal "
            "in the code, because then the registry would stop being the "
            "record of what was done"
        )
    return rows


def repair_otu_table(otu: pd.DataFrame, missing_rows: Sequence[str],
                     expected_libraries: Sequence[str]) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Restore the omitted all-zero rows, and check the result is the full set.

    Refuses to run if a library the registry lists as missing is in fact
    present: that means the deposit changed under us, and the repair recorded
    against the published version can no longer be trusted.
    """
    key = otu.columns[0]
    table = otu.copy()
    table[key] = table[key].astype(str).str.strip()
    present = list(table[key])

    already = sorted(set(missing_rows) & set(present))
    if already:
        raise ValueError(
            f"{OTU_FILE} already contains {already}, which the registry lists as "
            "missing. The deposit has changed since it was screened: re-screen it "
            "with `sieve screen` and update config/screening_candidates.yaml "
            "before building."
        )

    virus_cols = [c for c in table.columns if c != key]
    added = pd.DataFrame({key: list(missing_rows)})
    for col in virus_cols:
        added[col] = 0.0
    repaired = pd.concat([table, added], ignore_index=True)

    expected = {str(x).strip() for x in expected_libraries}
    got = set(repaired[key])
    if got != expected:
        raise ValueError(
            "repaired OTU table does not match the published library list: "
            f"missing {sorted(expected - got)}, unexpected {sorted(got - expected)}"
        )

    diag = {
        "rows_published": len(present),
        "rows_restored": len(missing_rows),
        "rows_after_repair": len(repaired),
        "restored_library_ids": list(missing_rows),
        "justification": "Xiang et al. 2026, Results: all 68 libraries were analyzed",
    }
    return repaired, diag


def _virus_family(name: str) -> str:
    text = _normalize(name)
    hits = {fam for token, fam in _FAMILY_BY_TOKEN if re.search(rf"\b{token}\b", text)}
    # `orthopicobirnavirus` also matches `picobirnavirus`; both name one family,
    # so a single resolved family is still unambiguous.
    return hits.pop() if len(hits) == 1 else ""


def _library_habitat(animals: pd.DataFrame, vocabulary: dict[str, Sequence[str]]
                     ) -> tuple[pd.DataFrame, dict[str, Any]]:
    """One habitat per library, or ``unknown`` where the pool spans categories."""
    frame = animals.copy()
    frame["habitat_category"] = frame["Habitat_type"].map(
        lambda v: habitat_category(v, vocabulary)
    )

    unmapped = sorted(
        {str(v).strip() for v, c in zip(frame["Habitat_type"], frame["habitat_category"],
                                        strict=True) if c == "unknown"}
    )

    grouped = frame.groupby("Library_ID", sort=True)
    rows = []
    for library_id, block in grouped:
        categories = sorted(set(block["habitat_category"]))
        pure = len(categories) == 1
        composition = (
            block["Habitat_type"].astype(str).str.strip().value_counts().to_dict()
        )
        rows.append(
            {
                "library_id": str(library_id),
                "habitat": categories[0] if pure else "unknown",
                "habitat_pure": pure,
                "habitat_categories": ";".join(categories),
                "habitat_raw": ";".join(f"{k}:{v}" for k, v in composition.items()),
                "n_animals": len(block),
                "region": str(block["Collection_Location"].iat[0]),
                "geo_group": str(block["GEO_Group"].iat[0]),
                "latitude": float(pd.to_numeric(block["N"], errors="coerce").mean()),
                "longitude": float(pd.to_numeric(block["E"], errors="coerce").mean()),
                "n_coordinates": int(
                    block[["N", "E"]].astype(str).drop_duplicates().shape[0]
                ),
            }
        )
    out = pd.DataFrame(rows)

    pure = out[out["habitat_pure"]]
    coords = frame[["N", "E"]].astype(str).agg(",".join, axis=1)
    coord_pure = frame.groupby(coords)["habitat_category"].nunique()
    diag = {
        "animals": len(frame),
        "animals_by_category": frame["habitat_category"].value_counts().to_dict(),
        "libraries": len(out),
        "libraries_habitat_pure": len(pure),
        "libraries_mixed": int((~out["habitat_pure"]).sum()),
        "animals_in_mixed_libraries": int(out.loc[~out["habitat_pure"], "n_animals"].sum()),
        "pure_libraries_by_category": pure["habitat"].value_counts().to_dict(),
        "animals_in_pure_libraries": int(pure["n_animals"].sum()),
        "unmapped_habitat_values": unmapped,
        # Not modelled — see the module docstring. Recorded because it says what
        # an unpooled release of this dataset would be worth.
        "distinct_animal_coordinates": len(coord_pure),
        "habitat_pure_coordinates": int((coord_pure == 1).sum()),
    }
    return out, diag


def _reachable_contrast(sites: pd.DataFrame, libraries: pd.DataFrame,
                        hosts: pd.DataFrame, filters: dict[str, Any]) -> dict[str, Any]:
    """Say plainly which habitat pair this dataset can actually support.

    The shipped default pair is settlement vs wild. This deposit has no wild
    arm at all, so a run left on the default would quietly produce an empty
    contrast. Reporting the reachable pair here is what turns that into a
    visible fact rather than an empty result.
    """
    habitat = sites.set_index("site_id")["habitat"]
    species = hosts.set_index("host_id")["host_species_resolved"]
    lib = libraries.copy()
    lib["habitat"] = lib["site_id"].map(habitat)
    lib["host"] = lib["host_id"].map(species)
    lib["animals"] = lib["host_id"].map(hosts.set_index("host_id")["pool_size"])

    counts = lib["habitat"].value_counts().to_dict()
    configured = (filters.get("habitat_contrast") or {})
    exposed = str(configured.get("exposed", "settlement"))
    reference = str(configured.get("reference", "wild"))

    options = []
    levels = [h for h in counts if h != "unknown"]
    for i, a in enumerate(levels):
        for b in levels[i + 1:]:
            pair = lib[lib["habitat"].isin([a, b])]
            both = [
                host for host, block in pair.groupby("host")
                if block["habitat"].nunique() == 2
            ]
            overlap = pair[pair["host"].isin(both)]
            options.append(
                {
                    "pair": [a, b],
                    "libraries": len(pair),
                    "libraries_after_overlap": len(overlap),
                    "animals": int(pair["animals"].sum()),
                    "animals_after_overlap": int(overlap["animals"].sum()),
                    "host_species_in_both_arms": sorted(both),
                }
            )
    options.sort(key=lambda o: o["libraries_after_overlap"], reverse=True)

    configured_reachable = counts.get(exposed, 0) > 0 and counts.get(reference, 0) > 0
    return {
        "configured_pair": [exposed, reference],
        "configured_pair_reachable": bool(configured_reachable),
        "libraries_by_habitat": counts,
        "available_pairs": options,
        "note": (
            f"config/viral_filters.yaml asks for {exposed} vs {reference}; this "
            f"dataset has no '{reference}' arm."
            if not configured_reachable else
            f"configured pair {exposed} vs {reference} is present in this dataset."
        ),
    }


def build_xiang2026(
    deposit_dir: str | Path,
    mapping_cfg: dict[str, Any] | None = None,
    filters: dict[str, Any] | None = None,
    registry: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build the canonical tables for this deposit.

    Returns ``{"tables": {...}, "diagnostics": {...}}`` in the same shape as
    ``sieve.harmonize.canonical.build_canonical``, so the result drops straight
    into ``sieve.quantify.matrix.build_analysis_frame``.
    """
    mapping_cfg = mapping_cfg if mapping_cfg is not None else load_config("metadata_mapping")
    filters = filters if filters is not None else load_config("viral_filters")
    vocabulary = ((mapping_cfg.get("vocabularies") or {}).get("habitat") or {})

    raw = load_deposit(deposit_dir)
    animals, lib_meta, otu = raw["animals"], raw["libraries"], raw["otu"]

    lib_meta["Library"] = lib_meta["Library"].astype(str).str.strip()
    expected = list(lib_meta["Library"])

    repaired, repair_diag = repair_otu_table(
        otu, repair_rows_from_registry(registry), expected
    )
    key = repaired.columns[0]
    repaired = repaired.set_index(key).reindex(expected)

    per_library, habitat_diag = _library_habitat(animals, vocabulary)
    per_library = per_library.set_index("library_id").reindex(expected)
    missing_meta = [lib for lib in expected if pd.isna(per_library.loc[lib, "n_animals"])]
    if missing_meta:
        raise ValueError(
            f"libraries present in {LIBRARIES_FILE} but with no animals in "
            f"{ANIMALS_FILE}: {missing_meta}"
        )

    # --- sites: one catchment per pool ---------------------------------
    sites = pd.DataFrame(
        {
            "site_id": [f"{DATASET_ID}:{lib}" for lib in expected],
            "region": per_library["region"].to_numpy(),
            "country": "China",
            "habitat": per_library["habitat"].to_numpy(),
            "habitat_raw": per_library["habitat_raw"].to_numpy(),
            "latitude": per_library["latitude"].to_numpy(),
            "longitude": per_library["longitude"].to_numpy(),
            "geo_resolution": [
                f"centroid of {int(n)} animal coordinates in the pool"
                for n in per_library["n_coordinates"]
            ],
        }
    )

    # --- hosts: one documented pool per library -------------------------
    species = lib_meta.set_index("Library")["Host_species"].astype(str).str.strip()
    pool_size = pd.to_numeric(lib_meta.set_index("Library")["Individual_number"], errors="coerce")
    hosts = pd.DataFrame(
        {
            "host_id": [f"{DATASET_ID}:{lib}" for lib in expected],
            "site_id": sites["site_id"],
            "host_species": [species[lib] for lib in expected],
            "host_species_resolved": [species[lib].replace("_", " ") for lib in expected],
            "host_genus": [species[lib].replace("_", " ").split()[0] for lib in expected],
            "host_family": "Muridae",
            "pool_status": "pool",
            "pool_size": [float(pool_size[lib]) for lib in expected],
            # Pools are conspecific by construction: the paper pools "RNA samples
            # from conspecific rodents sharing geographic origin and collection year".
            "mixed_species_pool": False,
            "collection_date": [str(v) for v in lib_meta.set_index("Library")["Year"].reindex(expected)],
        }
    )

    # --- libraries -------------------------------------------------------
    depth = pd.to_numeric(lib_meta.set_index("Library")["Non-rRNA_reads"], errors="coerce")
    organ = lib_meta.set_index("Library")["Organ"].astype(str).str.strip()
    year = pd.to_numeric(lib_meta.set_index("Library")["Year"], errors="coerce")
    first_year = float(np.nanmin(year.to_numpy())) if len(year) else 0.0
    libraries = pd.DataFrame(
        {
            "library_id": expected,
            "host_id": hosts["host_id"],
            "site_id": sites["site_id"],
            "tissue": [organ[lib] for lib in expected],
            "tissue_group": "gut",
            "read_depth": [float(depth[lib]) for lib in expected],
            "effective_depth": [float(depth[lib]) for lib in expected],
            "effective_depth_definition": "non-rRNA reads, as published in supplementary data 2",
            "sequencing_batch": [str(v) for v in lib_meta.set_index("Library")["Group"].reindex(expected)],
            "sra_run": None,
            "bioproject": "CRA027291",
            "collection_date": [str(int(year[lib])) if pd.notna(year[lib]) else None
                                for lib in expected],
            "collection_time_numeric": [float(year[lib] - first_year) if pd.notna(year[lib]) else np.nan
                                        for lib in expected],
            "screened_panel": "xiang2026_vertebrate_associated_35",
            "is_negative_control": False,
        }
    )

    # --- viruses ---------------------------------------------------------
    virus_names = [str(c) for c in repaired.columns]
    virus_src = pd.DataFrame(
        {
            "virus_id": virus_names,
            "virus_name": virus_names,
            "virus_family": [_virus_family(n) or None for n in virus_names],
            "classification_evidence": "genus or species name in the published OTU table",
            "representative_accession": None,
            "mammal_associated": True,
        }
    )
    viruses = _build_viruses_table(virus_src, filters)

    # --- detections ------------------------------------------------------
    restored = set(repair_diag["restored_library_ids"])
    long = (
        repaired.reset_index()
        .melt(id_vars=key, var_name="virus_id", value_name="abundance")
        .rename(columns={key: "library_id"})
    )
    long["abundance"] = pd.to_numeric(long["abundance"], errors="coerce").fillna(0.0)
    positive = long["abundance"] > 0
    detections = pd.DataFrame(
        {
            "library_id": long["library_id"].astype(str),
            "virus_id": long["virus_id"].astype(str),
            # Nothing is `unassessable`: the paper states all 68 libraries were
            # analyzed, so every cell has a response.
            "detection": np.where(positive, "positive", "negative"),
            "y": np.where(positive, 1.0, 0.0),
            "mapped_reads": np.nan,      # RPM is published; raw counts are not
            "coverage_breadth": np.nan,
            "abundance": long["abundance"].to_numpy(),
            "evidence": "published_table",
            "flag": [
                "restored_all_zero_row" if lib in restored else None
                for lib in long["library_id"]
            ],
        }
    )

    crosswalk = pd.DataFrame(
        {
            "entity": "libraries",
            "source_id": expected,
            "canonical_id": expected,
            "source_table": LIBRARIES_FILE,
            "source_column": "Library",
            "evidence": "published library identifier carried through unchanged",
            "produced_by": "sieve.harmonize.xiang2026",
        }
    )

    diagnostics = {
        "dataset": DATASET_ID,
        "deposit_dir": str(Path(deposit_dir)),
        "repair": repair_diag,
        "habitat": habitat_diag,
        "counts": {
            "sites": len(sites),
            "hosts": len(hosts),
            "libraries": len(libraries),
            "viruses": len(viruses),
            "viruses_eligible": int(viruses["eligible"].sum()) if len(viruses) else 0,
            "detections_cells": len(detections),
            "detections_positive": int(positive.sum()),
            "detections_negative": int((~positive).sum()),
            "zero_fraction": float((~positive).mean()),
        },
        "contrast": _reachable_contrast(sites, libraries, hosts, filters),
        "pooled": True,
        "pool_size_median": float(hosts["pool_size"].median()),
    }

    return {
        "tables": {
            "sites": sites,
            "hosts": hosts,
            "libraries": libraries,
            "viruses": viruses,
            "detections": detections,
            # Empty, but typed: an untyped empty frame carries object columns
            # and trips the schema's dtype check with a warning about data
            # that is not there.
            "ecology": pd.DataFrame(
                {
                    "site_id": pd.Series(dtype="object"),
                    "forest_cover": pd.Series(dtype="float64"),
                    "humidity": pd.Series(dtype="float64"),
                    "temperature": pd.Series(dtype="float64"),
                    "precipitation": pd.Series(dtype="float64"),
                    "diet": pd.Series(dtype="object"),
                }
            ),
            "crosswalk": crosswalk,
        },
        "diagnostics": diagnostics,
    }


def run_build_xiang2026(
    deposit_dir: str | Path,
    out_dir: str | Path,
    mapping_config: str = "metadata_mapping",
    filters_config: str = "viral_filters",
) -> dict[str, Any]:
    """Build the canonical tables and write them, with a run record."""
    from sieve.core.io import write_json, write_table
    from sieve.core.run_record import RunRecord
    from sieve.core.schema import check_foreign_keys, validate_table

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    record = RunRecord(
        step="harmonize_xiang2026",
        params={"deposit_dir": str(deposit_dir),
                "mapping_config": mapping_config,
                "filters_config": filters_config},
    )

    deposit = Path(deposit_dir)
    for name in (ANIMALS_FILE, LIBRARIES_FILE, OTU_FILE):
        try:
            record.add_input(_find(deposit, name), role=f"deposit:{name}")
        except DepositError as exc:
            record.error(str(exc))
            record.finish(out / "run_record_xiang2026.json", status="failed")
            raise

    built = build_xiang2026(
        deposit_dir,
        mapping_cfg=load_config(mapping_config),
        filters=load_config(filters_config),
    )
    tables = built["tables"]

    schema_problems: dict[str, Any] = {}
    written: dict[str, str] = {}
    for name, df in tables.items():
        issues = validate_table(df, name, strict=False)
        if issues:
            schema_problems[name] = issues
            for issue in issues:
                record.warn(f"{name}: {issue}")
        path = write_table(df, out / name)
        written[name] = str(path)
        record.add_output(path, role=f"canonical:{name}")

    fk_problems = check_foreign_keys(tables, strict=False)
    for problem in fk_problems:
        record.warn(f"foreign key: {problem}")

    diagnostics = dict(built["diagnostics"])
    diagnostics["schema_problems"] = schema_problems
    diagnostics["foreign_key_problems"] = fk_problems
    diag_path = write_json(diagnostics, out / "xiang2026_diagnostics.json")
    record.add_output(diag_path, role="diagnostics")

    status = "ok" if not schema_problems and not fk_problems else "warning"
    record.finish(out / "run_record_xiang2026.json", status=status)
    return {"tables": written, "diagnostics": str(diag_path),
            "status": status, "summary": built["diagnostics"]}
