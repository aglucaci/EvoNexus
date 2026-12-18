"""Build the canonical tables from the Xin et al. 2025 Guangdong deposit.

*Infectome analysis of small mammals in Southern China reveals pathogen
ecology and emerging risks*, Nature Communications 16:11299,
DOI 10.1038/s41467-025-66462-9.

This deposit gets its own builder for three reasons, each of which a generic
column mapping would get wrong in a way that is hard to see afterwards.

**The right matrix is not the one in the GitHub repo.** The repo's
``fig2_RPM_Table.csv`` is 76 pathogens x 653 *animals*. The article's
Supplementary Table 4 is the same pathogens x 1,168 *libraries*, which is the
unit the model works in, and it is the larger of the two. Per-library depth
comes from Supplementary Table 2 rather than from SRA RunInfo, so no network
join is needed. Only two files are read: Supplementary Table 1 duplicates, for
693 animals, fields that Table 2 carries for all 858.

**Two thirds of the libraries are unassessable, and that is not a defect.**
Supplementary Table 2 lists 2,408 libraries; the matrix holds 1,168 of them.
The exclusion rule is stated nowhere in the paper. It is demonstrably not a
depth cut — the retained and excluded libraries have overlapping depth
distributions — and demonstrably not selection on the outcome, because 197 of
the retained libraries are all-zero. Since no rule can be read off the data,
the 1,240 absent libraries are coded ``unassessable``: present in the
``libraries`` table, carrying no response, never imputed as zeros. This is
the case the three-state response exists for.

**There is no habitat label, at any level, and it cannot be recovered.**
Every site here is ``unknown``. The design placed 200 cages in each of two
habitats at the *same* localities — "2-3 cages at the corners of farmers'
homes" against "2-5 cages ... in brushwood or gullies of agricultural areas"
— so both arms share one coordinate and no spatial join can separate them.
693 animals sit on 81 distinct coordinate pairs, up to 48 on one. The only
habitat information published is Table 1's aggregate agricultural/residential
counts per region x season x species. This dataset therefore contributes
nothing to the primary habitat contrast and everything to host, lineage and
depth structure; the builder says so in its diagnostics rather than leaving
it to be discovered during fitting.

A note on counts, because the numbers do not agree and the disagreement is
real rather than a parsing error: Supplementary Table 4 carries 77 rows while
the paper reports 76 species. The extra row is *Guangdong rodent
aleptorquevirus* (Anelloviridae), which the article's "12 DNA viruses" count
omits. All 77 are kept — dropping a row to make a total match would be
fitting the data to the abstract — and lineage eligibility is left to
``config/viral_filters.yaml`` as for every other source.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from sieve.core.config import load_config
from sieve.core.io import read_excel
from sieve.harmonize.canonical import _build_viruses as _build_viruses_table

DATASET_ID = "xin2025_guangdong"
REGISTRY_KEY = "xin2025_guangdong"

#: Springer's supplementary filenames, and the friendlier aliases a human is
#: likely to have saved them under. Looked up in order.
LIBRARIES_FILE = ("41467_2025_66462_MOESM4_ESM.xlsx", "supplementary_table_2.xlsx")
MATRIX_FILE = ("41467_2025_66462_MOESM6_ESM.xlsx", "supplementary_table_4.xlsx")

#: Supplementary Table 1 (MOESM3) is deliberately NOT read. It is per-animal
#: coordinates and host taxonomy for 693 animals, every field of which
#: Supplementary Table 2 also carries — for all 858. Reading both would mean
#: choosing which to believe where they disagree, for no gain.

#: Each sheet opens with a title row and a blank row, so the real header sits
#: lower. Hard-coded rather than sniffed: a sniffer that guesses wrong shifts
#: every column by one and still produces a plausible table.
_LIBRARIES_HEADER = 2
#: In the matrix, row 2 names the metadata columns and row 3 the library IDs.
_MATRIX_LABEL_ROW = 2
_MATRIX_ID_ROW = 3
_MATRIX_FIRST_DATA_ROW = 4
_MATRIX_META_COLS = 4

#: The RPM denominator the paper uses is reads after rRNA removal.
EFFECTIVE_DEPTH_COLUMN = "Read Number after remove rRNA associated reads"
EFFECTIVE_DEPTH_DEFINITION = (
    "reads remaining after quality control and rRNA removal, as published in "
    "Supplementary Table 2; this is the denominator of the paper's own RPM"
)

_TISSUE_GROUPS = {"lung": "respiratory", "spleen": "other_organ", "gut": "gut"}


class DepositError(FileNotFoundError):
    """Raised when the deposit does not hold a file the builder needs."""


def _find(deposit: Path, names: Sequence[str]) -> Path:
    """Locate one of ``names`` anywhere under ``deposit``."""
    for name in names:
        direct = deposit / name
        if direct.is_file():
            return direct
    lowered = {n.lower() for n in names}
    for child in sorted(deposit.rglob("*")):
        if child.is_file() and child.name.lower() in lowered:
            return child
    raise DepositError(
        f"{deposit} holds none of {list(names)}. Fetch them from Springer:\n"
        "  https://static-content.springer.com/esm/"
        "art%3A10.1038%2Fs41467-025-66462-9/MediaObjects/"
        "41467_2025_66462_MOESM{4,6}_ESM.xlsx"
    )


def load_deposit(deposit_dir: str | Path) -> dict[str, pd.DataFrame]:
    """Read the three supplementary tables this builder needs."""
    deposit = Path(deposit_dir)
    if not deposit.is_dir():
        raise DepositError(f"{deposit} is not a directory")

    libraries = read_excel(_find(deposit, LIBRARIES_FILE), header=_LIBRARIES_HEADER)
    libraries.columns = [str(c).strip() for c in libraries.columns]
    matrix = read_excel(_find(deposit, MATRIX_FILE), header=None)
    return {"libraries": libraries, "matrix": matrix}


def parse_matrix(matrix: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split the matrix sheet into (pathogen annotation, RPM block).

    The RPM block is indexed by pathogen name and keyed by library ID.
    """
    labels = [str(v).strip() for v in matrix.iloc[_MATRIX_LABEL_ROW].tolist()]
    if labels[:3] != ["Species", "Family", "Type"]:
        raise ValueError(
            "Supplementary Table 4 does not begin with Species/Family/Type at row "
            f"{_MATRIX_LABEL_ROW}; got {labels[:4]}. The sheet layout has changed, "
            "so the header offsets in this module need rechecking before use."
        )
    ids = [str(v).strip() for v in
           matrix.iloc[_MATRIX_ID_ROW].tolist()[_MATRIX_META_COLS:]]
    body = matrix.iloc[_MATRIX_FIRST_DATA_ROW:]
    annotation = pd.DataFrame({
        "virus_name": [str(v).strip() for v in body.iloc[:, 0]],
        "virus_family": [str(v).strip() for v in body.iloc[:, 1]],
        "organism_type": [str(v).strip() for v in body.iloc[:, 2]],
    })
    if annotation["virus_name"].duplicated().any():
        dup = annotation.loc[annotation["virus_name"].duplicated(), "virus_name"]
        raise ValueError(f"duplicate pathogen names in the matrix: {sorted(set(dup))}")
    rpm = body.iloc[:, _MATRIX_META_COLS:].apply(pd.to_numeric, errors="coerce")
    rpm.index = annotation["virus_name"].to_numpy()
    rpm.columns = ids
    return annotation, rpm


def _decimal_years(dates: pd.Series) -> np.ndarray:
    """Years elapsed since the first collection date, as the schema expects.

    Dates here are "2021-12" month strings. Anything unparseable becomes NaN
    rather than 0, which would place an unknown date at the study's start.
    """
    parsed = pd.to_datetime(dates.astype(str), errors="coerce", format="mixed")
    if parsed.notna().any():
        first = parsed.min()
        return ((parsed - first).dt.days / 365.25).to_numpy(dtype=float)
    return np.full(len(dates), np.nan)


def _region_code(animal_id: str) -> str:
    """The region-and-season prefix of an animal ID, e.g. M2112DB."""
    text = str(animal_id).strip()
    return text[:7] if len(text) >= 7 else text


def build_xin2025(
    deposit_dir: str | Path,
    mapping_cfg: dict[str, Any] | None = None,
    filters: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build the canonical tables for this deposit.

    Returns ``{"tables": {...}, "diagnostics": {...}}`` in the same shape as
    ``sieve.harmonize.canonical.build_canonical``.
    """
    mapping_cfg = mapping_cfg if mapping_cfg is not None else load_config("metadata_mapping")
    filters = filters if filters is not None else load_config("viral_filters")

    raw = load_deposit(deposit_dir)
    lib_meta = raw["libraries"]
    annotation, rpm = parse_matrix(raw["matrix"])

    lib_meta["Library ID"] = lib_meta["Library ID"].astype(str).str.strip()
    lib_meta["Animal ID"] = lib_meta["Animal ID"].astype(str).str.strip()
    lib_meta = lib_meta[lib_meta["Library ID"].str.len() > 0]
    expected = list(lib_meta["Library ID"])

    unknown_in_matrix = sorted(set(rpm.columns) - set(expected))
    if unknown_in_matrix:
        raise ValueError(
            f"{len(unknown_in_matrix)} libraries appear in Supplementary Table 4 "
            f"but not in Supplementary Table 2, e.g. {unknown_in_matrix[:5]}. The "
            "two tables no longer agree; do not build from them until they do."
        )
    assessed = [lib for lib in expected if lib in set(rpm.columns)]
    unassessed = [lib for lib in expected if lib not in set(rpm.columns)]

    # --- sites: one per region-and-season code, habitat unknown throughout ---
    lib_meta["region_code"] = lib_meta["Animal ID"].map(_region_code)
    site_rows = (
        lib_meta.groupby("region_code")
        .agg(region=("Region", "first"),
             latitude=("Longtitude", "size"))   # placeholder, replaced below
        .reset_index()
    )
    coords = lib_meta.groupby("region_code")[["Latitude", "Longtitude"]].first()
    sites = pd.DataFrame({
        "site_id": [f"{DATASET_ID}:{code}" for code in site_rows["region_code"]],
        "region": site_rows["region"].astype(str).to_numpy(),
        "country": "China",
        # Not a parsing gap: the habitat label is unpublished and, because both
        # arms were trapped at the same localities, unrecoverable from this
        # deposit. See the module docstring.
        "habitat": "unknown",
        "habitat_raw": "",
        "latitude": pd.to_numeric(
            coords.loc[site_rows["region_code"], "Latitude"], errors="coerce").to_numpy(),
        "longitude": pd.to_numeric(
            coords.loc[site_rows["region_code"], "Longtitude"], errors="coerce").to_numpy(),
        "geo_resolution": "trapping locality, 2-7 decimal places as published",
    })

    # --- hosts: one row per animal, unpooled -------------------------------
    per_animal = (
        lib_meta.groupby("Animal ID")
        .agg(host_species=("Host Taxonomy", "first"),
             region_code=("region_code", "first"),
             collection_date=("Date", "first"))
        .reset_index()
    )
    hosts = pd.DataFrame({
        "host_id": [f"{DATASET_ID}:{a}" for a in per_animal["Animal ID"]],
        "site_id": [f"{DATASET_ID}:{c}" for c in per_animal["region_code"]],
        "host_species": per_animal["host_species"].astype(str).to_numpy(),
        "host_species_resolved": per_animal["host_species"].astype(str).to_numpy(),
        "host_genus": [str(s).split(" ")[0] for s in per_animal["host_species"]],
        "host_family": "",
        "pool_status": "individual",
        "pool_size": 1.0,
        "mixed_species_pool": False,
        "collection_date": per_animal["collection_date"].astype(str).to_numpy(),
    })

    # --- libraries: all of them, assessed or not ---------------------------
    tissue = lib_meta["Tissue"].astype(str).str.strip()
    depth = pd.to_numeric(lib_meta[EFFECTIVE_DEPTH_COLUMN], errors="coerce")
    libraries = pd.DataFrame({
        "library_id": [f"{DATASET_ID}:{lib}" for lib in expected],
        "host_id": [f"{DATASET_ID}:{a}" for a in lib_meta["Animal ID"]],
        "site_id": [f"{DATASET_ID}:{c}" for c in lib_meta["region_code"]],
        "tissue": tissue.to_numpy(),
        "tissue_group": tissue.str.lower().map(_TISSUE_GROUPS).fillna("other_organ").to_numpy(),
        "read_depth": pd.to_numeric(lib_meta["Original Read Number"], errors="coerce").to_numpy(),
        "effective_depth": depth.to_numpy(),
        "effective_depth_definition": EFFECTIVE_DEPTH_DEFINITION,
        "sequencing_batch": lib_meta["Time-Season"].astype(str).to_numpy(),
        "sra_run": "",
        "bioproject": "PRJNA1238520",
        "collection_date": lib_meta["Date"].astype(str).to_numpy(),
        "collection_time_numeric": _decimal_years(lib_meta["Date"]),
        "screened_panel": [
            "xin2025_supplementary_table_4" if lib in set(assessed) else ""
            for lib in expected
        ],
        "is_negative_control": False,
    })

    # --- viruses -----------------------------------------------------------
    # This deposit is an *infectome*: 30 of its 77 rows are eukaryotic
    # parasites and 5 are bacteria. They are kept as rows and marked
    # non-mammal-associated, so lineage eligibility stays one decision made in
    # config/viral_filters.yaml rather than a filter hidden in this builder.
    is_virus = annotation["organism_type"].str.contains("virus", case=False, na=False)
    virus_src = pd.DataFrame({
        "virus_id": [f"{DATASET_ID}:{n}" for n in annotation["virus_name"]],
        "virus_family": annotation["virus_family"].to_numpy(),
        "virus_name": annotation["virus_name"].to_numpy(),
        "classification_evidence": annotation["organism_type"].to_numpy(),
        "representative_accession": None,
        "mammal_associated": is_virus.to_numpy(),
    })
    viruses = _build_viruses_table(virus_src, filters)

    # --- detections: every library x pathogen cell, three states -----------
    n_lib, n_vir = len(expected), len(annotation)
    lib_index = pd.Index(expected)
    block = rpm.reindex(columns=expected)          # unassessed columns -> NaN
    values = block.to_numpy(dtype=float).T          # libraries x pathogens
    assessed_mask = np.isin(lib_index, list(rpm.columns))[:, None]
    assessed_mask = np.repeat(assessed_mask, n_vir, axis=1)

    detection = np.full((n_lib, n_vir), "unassessable", dtype=object)
    y = np.full((n_lib, n_vir), np.nan)
    positive = assessed_mask & (values > 0)
    negative = assessed_mask & ~(values > 0)
    detection[positive] = "positive"
    detection[negative] = "negative"
    y[positive] = 1.0
    y[negative] = 0.0

    detections = pd.DataFrame({
        "library_id": np.repeat(libraries["library_id"].to_numpy(), n_vir),
        "virus_id": np.tile(viruses["virus_id"].to_numpy(), n_lib),
        "detection": detection.ravel(),
        "y": y.ravel(),
        "abundance": np.where(assessed_mask, values, np.nan).ravel(),
        "evidence": np.where(assessed_mask, "published_table", "not_screened").ravel(),
    })

    diagnostics = {
        "dataset": DATASET_ID,
        "doi": "10.1038/s41467-025-66462-9",
        "libraries_total": n_lib,
        "libraries_assessed": len(assessed),
        "libraries_unassessable": len(unassessed),
        "animals": int(per_animal.shape[0]),
        "sites": int(sites.shape[0]),
        "pathogens": n_vir,
        "pathogens_by_type": annotation["organism_type"].value_counts().to_dict(),
        "cells_total": int(n_lib * n_vir),
        "cells_assessable": int(assessed_mask.sum()),
        "cells_positive": int(positive.sum()),
        "cells_negative": int(negative.sum()),
        "cells_unassessable": int((~assessed_mask).sum()),
        "all_zero_assessed_libraries": int(
            ((values > 0).sum(axis=1) == 0)[np.isin(lib_index, list(rpm.columns))].sum()
        ),
        "habitat": {
            "available": False,
            "reason": (
                "No habitat label is published at animal, library or site level. "
                "Both arms were trapped at the same localities, so it cannot be "
                "reconstructed from the coordinates either. Every site is coded "
                "unknown and this dataset contributes nothing to the primary "
                "habitat contrast."
            ),
        },
        "contrast_reachable": [],
    }

    tables = {
        "sites": sites,
        "hosts": hosts,
        "libraries": libraries,
        "viruses": viruses,
        "detections": detections,
    }
    return {"tables": tables, "diagnostics": diagnostics}


def run_build_xin2025(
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
        step="harmonize_xin2025",
        params={"deposit_dir": str(deposit_dir),
                "mapping_config": mapping_config,
                "filters_config": filters_config},
    )

    deposit = Path(deposit_dir)
    for names in (LIBRARIES_FILE, MATRIX_FILE):
        try:
            record.add_input(_find(deposit, names), role=f"deposit:{names[0]}")
        except DepositError as exc:
            record.error(str(exc))
            record.finish(out / "run_record_xin2025.json", status="failed")
            raise

    built = build_xin2025(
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
    diag_path = write_json(diagnostics, out / "xin2025_diagnostics.json")
    record.add_output(diag_path, role="diagnostics")

    status = "ok" if not schema_problems and not fk_problems else "warning"
    record.finish(out / "run_record_xin2025.json", status=status)
    return {"tables": written, "diagnostics": str(diag_path),
            "status": status, "summary": built["diagnostics"]}
