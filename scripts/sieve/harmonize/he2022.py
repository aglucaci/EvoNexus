"""Build the canonical tables from the He et al. 2022 game-animal deposit.

*Virome characterization of game animals in China reveals a spectrum of
emerging pathogens*, Cell 185(7):1117-1129.e8,
DOI 10.1016/j.cell.2022.02.014.

This is the cleanest library-grain deposit in the registry, and the largest.
239 pooled libraries, 1,941 animals, 18 species in five mammalian orders.
Table S2 is 102 viral species x 239 libraries; Table S1 names all 239 with
species, province, city, sample type, collection date, pool size and living
condition. The two agree on every library name in both directions, so unlike
the Wuhan/Shenzhen deposit nothing has to be reconstructed.

Four things about it decide how this builder behaves.

**The abundance floor is stated, not inferred.** The sheet is named
``Table S2 virus_RPM (RPM>=10)``. A zero therefore means "below 10 RPM in a
library that was screened", which is a negative at a declared threshold — the
same status as any other tested-and-absent cell, and a better footing than
the Wuhan/Shenzhen floor, which had to be read off the smallest surviving
value. No cell here is ``unassessable``: every one of the 239 libraries was
screened against the same panel.

**It is not selection on the outcome, and both margins prove it.** 125 of the
239 library columns are entirely zero and 19 of the 102 virus rows are. A
matrix assembled from detections alone could show neither, so the zeros are
real rather than an artifact of how the table was built.

**The exposure variable is captivity, not urbanisation.** ``Living
condition`` is Breeding (175), Zoo (33) and Wild (31). Breeding farms are
animal agriculture, so they map to ``agricultural``; wild maps to ``wild``.
Zoos are deliberately left ``unknown`` by default. A zoo enclosure is a built
structure inside a settlement, but the animal's exposure is to keepers,
imported feed and other captive species rather than to a city — calling it
``settlement`` would silently make zoo pangolins comparable to city rats.
Pass ``zoo_habitat="settlement"`` to decide otherwise; the diagnostics record
which way it went either way.

The consequence is that this deposit yields an **agricultural-versus-wild**
estimand. That is a different quantity from the Wuhan/Shenzhen
settlement-versus-greenspace contrast, not a second measurement of it, and
the two must not be pooled as though they were.

**Depth is not in the deposit, and the builder will not invent it.** The
published tables give RPM but never the denominator. Read depth comes from
SRA RunInfo for BioProjects PRJNA793740 and PRJNA795267, whose
``LibraryName`` column carries exactly the 239 library identifiers of Table
S1. Rather than reach for the network mid-build, the builder expects the
RunInfo CSVs beside the spreadsheets and refuses with the two commands that
fetch them when they are absent. Without depth, ``build_analysis_frame``
drops every row — a failure that would otherwise show up as an empty ledger
long after the build appeared to succeed.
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
from sieve.harmonize.canonical import _build_viruses as _build_viruses_table

DATASET_ID = "he2022_game_animals"
REGISTRY_KEY = "he2022_game_animals"

#: Accepted names for the two spreadsheets, in preference order. The first is
#: the name the Elsevier CDN serves; the second is what a reader who renamed
#: them by table number would use.
LIBRARIES_FILE = ("mmc1.xlsx", "TableS1_libraries.xlsx", "supplementary_table_1.xlsx")
MATRIX_FILE = ("mmc2.xlsx", "TableS2_virus_RPM.xlsx", "supplementary_table_2.xlsx")

#: BioProjects holding the post-QC reads for all 239 libraries.
BIOPROJECTS = ("PRJNA793740", "PRJNA795267")

#: The stated abundance floor, from the name of the sheet in Table S2.
RPM_FLOOR = 10.0

#: Column in Table S1 that carries the exposure variable.
LIVING_CONDITION = "Living condition"

#: How `Living condition` maps onto the canonical habitat vocabulary. `None`
#: means "decided by the caller", which is true only of Zoo.
_LIVING_CONDITION_HABITAT: dict[str, str | None] = {
    "breeding": "agricultural",
    "wild": "wild",
    "zoo": None,
}

#: Tissue groups, keyed by a substring of the verbatim `Sample type`. Checked
#: in order, so the more specific entries come first. A sample type naming
#: more than one site becomes `mixed`, because averaging gut and respiratory
#: tissue into one group would make the grouping meaningless.
_TISSUE_GROUPS: tuple[tuple[str, str], ...] = (
    ("mixed organs", "other_organ"),
    ("anal swab", "gut"),
    ("fecal", "gut"),
    ("faecal", "gut"),
    ("gut", "gut"),
    ("intestin", "gut"),
    ("throat swab", "respiratory"),
    ("nasal swab", "respiratory"),
    ("lung", "respiratory"),
    ("oral swab", "respiratory"),
    ("spleen", "other_organ"),
    ("liver", "other_organ"),
    ("kidney", "other_organ"),
    ("heart", "other_organ"),
    ("blood", "other_organ"),
)

#: The Order column of Table S1 holds six values, one of which is a
#: superorder. The paper's "five mammalian orders" is correct; this records
#: the discrepancy rather than quietly reassigning the rows.
_NOT_AN_ORDER = {"laurasiatheria"}


class DepositError(FileNotFoundError):
    """Raised when the deposit is missing a file the builder needs."""


def _normalize(text: Any) -> str:
    """Lowercase, collapse whitespace, strip the full-width colon."""
    if text is None or (isinstance(text, float) and np.isnan(text)):
        return ""
    cleaned = str(text).replace("：", ":")
    return re.sub(r"\s+", " ", cleaned).strip().lower()


def _find(deposit: Path, names: Sequence[str], what: str) -> Path:
    """Locate one of `names` in the deposit, searching one level down."""
    for name in names:
        direct = deposit / name
        if direct.is_file():
            return direct
    for name in names:
        matches = sorted(deposit.rglob(name))
        if matches:
            return matches[0]
    raise DepositError(
        f"{what} not found under {deposit}. Expected one of {list(names)}. "
        "Both spreadsheets come from the Elsevier CDN:\n"
        "  curl -O https://ars.els-cdn.com/content/image/"
        "1-s2.0-S0092867422001945-mmc1.xlsx\n"
        "  curl -O https://ars.els-cdn.com/content/image/"
        "1-s2.0-S0092867422001945-mmc2.xlsx"
    )


def _find_runinfo(deposit: Path) -> list[Path]:
    """Every RunInfo CSV in the deposit. Empty when none is present."""
    found: list[Path] = []
    for pattern in ("runinfo*.csv", "RunInfo*.csv", "*runinfo*.csv", "SraRunInfo*.csv"):
        found.extend(deposit.rglob(pattern))
    return sorted(set(found))


def load_deposit(deposit_dir: str | Path) -> dict[str, pd.DataFrame]:
    """Read the two spreadsheets and the RunInfo tables.

    Refuses rather than guessing when depth is unavailable: see the module
    docstring for why a NaN depth is worse than a hard failure here.
    """
    deposit = Path(deposit_dir)
    if not deposit.is_dir():
        raise DepositError(f"{deposit} is not a directory")

    libraries = read_excel(_find(deposit, LIBRARIES_FILE, "Table S1 (libraries)"))
    matrix = read_excel(
        _find(deposit, MATRIX_FILE, "Table S2 (virus RPM)"), header=0
    )

    runinfo_paths = _find_runinfo(deposit)
    if not runinfo_paths:
        commands = "\n".join(
            "  curl -s 'https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/"
            f"sra-db-be.cgi?rettype=runinfo&term={project}' -o runinfo_{project}.csv"
            for project in BIOPROJECTS
        )
        raise DepositError(
            f"No SRA RunInfo CSV under {deposit}, and this deposit publishes "
            "RPM without the depth denominator. The analysis frame requires a "
            "positive effective_depth and silently drops every row without "
            "one, so the build stops here rather than producing tables that "
            "look fine and contribute nothing.\n"
            "Fetch RunInfo for both BioProjects into the deposit directory:\n"
            f"{commands}"
        )

    runinfo = pd.concat(
        [pd.read_csv(path) for path in runinfo_paths], ignore_index=True
    )
    for column in ("LibraryName", "spots"):
        if column not in runinfo.columns:
            raise DepositError(
                f"RunInfo in {deposit} has no {column!r} column; the files in "
                f"{[p.name for p in runinfo_paths]} are not SRA RunInfo tables."
            )

    return {"libraries": libraries, "matrix": matrix, "runinfo": runinfo}


def habitat_for(living_condition: Any, zoo_habitat: str = "unknown") -> str:
    """Map a verbatim `Living condition` onto the canonical vocabulary."""
    key = _normalize(living_condition)
    if key not in _LIVING_CONDITION_HABITAT:
        return "unknown"
    mapped = _LIVING_CONDITION_HABITAT[key]
    return mapped if mapped is not None else zoo_habitat


def tissue_group(sample_type: Any) -> str:
    """Controlled tissue grouping, or `mixed` when more than one site is named."""
    text = _normalize(sample_type)
    if not text:
        return "unknown"
    hits = {group for token, group in _TISSUE_GROUPS if token in text}
    if not hits:
        return "unknown"
    if len(hits) > 1:
        return "mixed"
    return hits.pop()


def collection_year(value: Any) -> float:
    """Pull a four-digit year out of the several date formats in Table S1.

    The column mixes ``2020.07.12``, bare ``2019``, Excel integers and the
    occasional float. Anything without a plausible year yields NaN rather
    than a guess.
    """
    text = str(value).strip()
    if not text or text.lower() in {"nan", "none", "na"}:
        return float("nan")
    match = re.search(r"(19|20)\d{2}", text)
    if not match:
        return float("nan")
    return float(match.group(0))


def _reachable_contrast(
    sites: pd.DataFrame, libraries: pd.DataFrame, hosts: pd.DataFrame,
    filters: dict[str, Any],
) -> dict[str, Any]:
    """Which habitat pairs survive the overlap gate, and with how much data."""
    joined = (
        libraries[["library_id", "site_id", "host_id"]]
        .merge(sites[["site_id", "habitat"]], on="site_id", how="left")
        .merge(hosts[["host_id", "host_species_resolved"]], on="host_id", how="left")
    )
    known = joined[joined["habitat"] != "unknown"]
    pairs: dict[str, Any] = {}
    habitats = sorted(known["habitat"].unique())
    for i, left in enumerate(habitats):
        for right in habitats[i + 1:]:
            subset = known[known["habitat"].isin([left, right])]
            per_species = subset.groupby("host_species_resolved")["habitat"].nunique()
            shared = sorted(per_species[per_species >= 2].index)
            kept = subset[subset["host_species_resolved"].isin(shared)]
            pairs[f"{left}_vs_{right}"] = {
                "libraries_total": len(subset),
                "libraries_after_overlap_gate": len(kept),
                "shared_host_species": shared,
            }

    # The config names the pair as `exposed` / `reference`; the keys above are
    # built from a sorted pair, so the lookup has to be sorted too or a
    # reachable contrast is reported as missing.
    declared = (filters.get("habitat_contrast") or {}) if filters else {}
    exposed = str(declared.get("exposed", "settlement"))
    reference = str(declared.get("reference", "wild"))
    primary = "_vs_".join(sorted((exposed, reference)))
    return {
        "pairs": pairs,
        "declared_primary_contrast": f"{exposed} vs {reference}",
        "declared_contrast_key": primary,
        "declared_contrast_reachable": bool(
            primary in pairs and pairs[primary]["libraries_after_overlap_gate"] > 0
        ),
        "habitat_counts": {
            str(k): int(v) for k, v in joined["habitat"].value_counts().items()
        },
    }


def build_he2022(
    deposit_dir: str | Path,
    mapping_cfg: dict[str, Any] | None = None,
    filters: dict[str, Any] | None = None,
    zoo_habitat: str = "unknown",
) -> dict[str, Any]:
    """Build the canonical tables for this deposit.

    Returns ``{"tables": {...}, "diagnostics": {...}}`` in the same shape as
    ``sieve.harmonize.canonical.build_canonical``.
    """
    mapping_cfg if mapping_cfg is not None else load_config("metadata_mapping")
    filters = filters if filters is not None else load_config("viral_filters")

    raw = load_deposit(deposit_dir)
    lib_meta, matrix, runinfo = raw["libraries"], raw["matrix"], raw["runinfo"]

    # --- agreement between the three sources ----------------------------
    if "Library" not in lib_meta.columns:
        raise ValueError(
            "Table S1 has no 'Library' column; its layout has changed and the "
            "builder would otherwise key the whole deposit on the wrong field."
        )
    lib_meta["Library"] = lib_meta["Library"].astype(str).str.strip()
    expected = list(lib_meta["Library"])
    if len(set(expected)) != len(expected):
        duplicates = sorted({x for x in expected if expected.count(x) > 1})
        raise ValueError(f"Table S1 repeats library identifiers: {duplicates}")

    meta_cols = list(matrix.columns[:3])
    if [_normalize(c) for c in meta_cols] != ["viruses", "taxonomy", "viral_species"]:
        raise ValueError(
            "Table S2 no longer begins with Viruses / Taxonomy / Viral_species "
            f"but with {meta_cols}; its layout has changed."
        )
    matrix_libs = [str(c).strip() for c in matrix.columns[3:]]

    only_s1 = sorted(set(expected) - set(matrix_libs))
    only_s2 = sorted(set(matrix_libs) - set(expected))
    if only_s1 or only_s2:
        raise ValueError(
            "Tables S1 and S2 no longer agree on the library set. "
            f"Only in S1: {only_s1[:8]}. Only in S2: {only_s2[:8]}. "
            "This deposit's guarantee is that they match exactly; a builder "
            "that papered over the difference would silently invent or drop "
            "libraries."
        )

    depth = (
        runinfo.assign(LibraryName=runinfo["LibraryName"].astype(str).str.strip())
        .groupby("LibraryName")["spots"]
        .sum()
    )
    missing_depth = sorted(set(expected) - set(depth.index))
    if missing_depth:
        raise ValueError(
            f"{len(missing_depth)} libraries have no SRA RunInfo row, e.g. "
            f"{missing_depth[:8]}. RunInfo for {', '.join(BIOPROJECTS)} covers "
            "all 239; a partial download would give some libraries a depth and "
            "silently drop the rest downstream."
        )

    virus_names = [str(v).strip() for v in matrix.iloc[:, 2]]
    if len(set(virus_names)) != len(virus_names):
        duplicates = sorted({v for v in virus_names if virus_names.count(v) > 1})
        raise ValueError(f"Table S2 repeats viral species names: {duplicates}")

    indexed = lib_meta.set_index("Library")

    # --- sites: one catchment per pool ----------------------------------
    province = indexed["Province"].astype(str).str.strip()
    city = indexed.get("City", pd.Series("", index=indexed.index)).astype(str).str.strip()
    living = indexed[LIVING_CONDITION]
    habitat = [habitat_for(living[lib], zoo_habitat) for lib in expected]

    sites = pd.DataFrame(
        {
            "site_id": [f"{DATASET_ID}:{lib}" for lib in expected],
            "region": [f"{province[lib]}:{city[lib]}".strip(":") for lib in expected],
            "country": "China",
            "habitat": habitat,
            "habitat_raw": [str(living[lib]).strip() for lib in expected],
            "latitude": np.nan,
            "longitude": np.nan,
            "geo_resolution": "province and city as published; no coordinates in the deposit",
        }
    )

    # --- hosts: one documented pool per library -------------------------
    species = indexed["species"].astype(str).str.strip()
    order = indexed["Order"].astype(str).str.strip()
    pool_size = pd.to_numeric(indexed["Number of animals"], errors="coerce")
    hosts = pd.DataFrame(
        {
            "host_id": [f"{DATASET_ID}:{lib}" for lib in expected],
            "site_id": sites["site_id"],
            "host_species": [species[lib] for lib in expected],
            "host_species_resolved": [species[lib] for lib in expected],
            "host_genus": [species[lib].split()[0] if species[lib] else None
                           for lib in expected],
            # The deposit gives order, not family. Recording the order here
            # would make `host_family` a lie that joins cleanly.
            "host_family": None,
            "pool_status": "pool",
            "pool_size": [float(pool_size[lib]) for lib in expected],
            # Table S1 names exactly one species per library.
            "mixed_species_pool": False,
            "collection_date": [str(indexed.loc[lib, "Collection date"]).strip()
                                for lib in expected],
        }
    )

    # --- libraries -------------------------------------------------------
    sample_type = indexed["Sample type"].astype(str)
    years = np.array([collection_year(indexed.loc[lib, "Collection date"])
                      for lib in expected])
    first_year = float(np.nanmin(years)) if np.isfinite(years).any() else 0.0
    libraries = pd.DataFrame(
        {
            "library_id": expected,
            "host_id": hosts["host_id"],
            "site_id": sites["site_id"],
            "tissue": [re.sub(r"\s+", " ", str(sample_type[lib])).strip()
                       for lib in expected],
            "tissue_group": [tissue_group(sample_type[lib]) for lib in expected],
            "read_depth": [float(depth[lib]) for lib in expected],
            "effective_depth": [float(depth[lib]) for lib in expected],
            "effective_depth_definition": (
                "post-QC spots from SRA RunInfo for "
                f"{' and '.join(BIOPROJECTS)}. The deposit publishes RPM but "
                "not its denominator, so this approximates rather than "
                "reproduces the normalisation the authors used."
            ),
            "sequencing_batch": None,
            "sra_run": [
                str(runinfo.loc[runinfo["LibraryName"].astype(str).str.strip() == lib,
                                "Run"].iloc[0])
                if "Run" in runinfo.columns
                and (runinfo["LibraryName"].astype(str).str.strip() == lib).any()
                else None
                for lib in expected
            ],
            "bioproject": "; ".join(BIOPROJECTS),
            "collection_date": [str(indexed.loc[lib, "Collection date"]).strip()
                                for lib in expected],
            "collection_time_numeric": [
                float(y - first_year) if np.isfinite(y) else np.nan for y in years
            ],
            "screened_panel": f"he2022_virus_rpm_{len(virus_names)}",
            "is_negative_control": False,
        }
    )

    # --- viruses ---------------------------------------------------------
    virus_src = pd.DataFrame(
        {
            "virus_id": virus_names,
            "virus_name": virus_names,
            # Family comes straight from the Taxonomy column rather than
            # being guessed from the species name.
            "virus_family": [str(t).strip() or None for t in matrix.iloc[:, 1]],
            "classification_evidence": (
                "Taxonomy column of Table S2, as published"
            ),
            "representative_accession": None,
            "mammal_associated": True,
        }
    )
    viruses = _build_viruses_table(virus_src, filters)

    # --- detections ------------------------------------------------------
    values = matrix.iloc[:, 3:].copy()
    values.columns = matrix_libs
    values.index = virus_names
    numeric = values.apply(pd.to_numeric, errors="coerce").fillna(0.0)

    long = (
        numeric.T.reindex(expected)
        .reset_index()
        .melt(id_vars="index", var_name="virus_id", value_name="abundance")
        .rename(columns={"index": "library_id"})
    )
    positive = long["abundance"] > 0
    detections = pd.DataFrame(
        {
            "library_id": long["library_id"].astype(str),
            "virus_id": long["virus_id"].astype(str),
            # Nothing is unassessable: all 239 libraries were screened
            # against the same panel, and the floor is declared.
            "detection": np.where(positive, "positive", "negative"),
            "y": np.where(positive, 1.0, 0.0),
            "mapped_reads": np.nan,   # RPM is published; raw counts are not
            "coverage_breadth": np.nan,
            "abundance": long["abundance"].to_numpy(),
            "evidence": "published_table",
            "flag": None,
        }
    )

    crosswalk = pd.DataFrame(
        {
            "entity": "libraries",
            "source_id": expected,
            "canonical_id": expected,
            "source_table": "Table S1",
            "source_column": "Library",
            "evidence": "published library identifier carried through unchanged",
            "produced_by": "sieve.harmonize.he2022",
        }
    )

    all_zero_libraries = int((numeric.sum(axis=0) == 0).sum())
    all_zero_viruses = int((numeric.sum(axis=1) == 0).sum())
    orders = {str(k): int(v) for k, v in order.value_counts().items()}

    diagnostics = {
        "dataset": DATASET_ID,
        "deposit_dir": str(Path(deposit_dir)),
        "repair": {"needed": False,
                   "reason": "Tables S1 and S2 agree on all library names"},
        "habitat": {
            "source_column": LIVING_CONDITION,
            "mapping": {"Breeding": "agricultural", "Wild": "wild",
                        "Zoo": zoo_habitat},
            "zoo_habitat": zoo_habitat,
            "zoo_note": (
                "A zoo enclosure sits inside a settlement but exposes its "
                "animals to keepers and imported feed rather than to the "
                "city. Left `unknown` unless the caller decides otherwise."
            ),
            "counts": {str(k): int(v) for k, v in
                       pd.Series(habitat).value_counts().items()},
            "raw_counts": {str(k): int(v) for k, v in living.value_counts().items()},
        },
        "abundance_floor": {
            "rpm": RPM_FLOOR,
            "stated": True,
            "evidence": "sheet name 'Table S2 virus_RPM (RPM>=10)'",
            "meaning": "a zero is below the floor in a screened library, not unassessed",
        },
        "selection_on_outcome": {
            "all_zero_libraries": all_zero_libraries,
            "all_zero_viruses": all_zero_viruses,
            "verdict": (
                "not selection on the outcome"
                if all_zero_libraries and all_zero_viruses
                else "CHECK: a margin with no all-zero entries is the signature "
                     "of a matrix built from detections alone"
            ),
        },
        "taxonomy_note": {
            "orders_in_deposit": orders,
            "not_an_order": sorted(
                k for k in orders if _normalize(k) in _NOT_AN_ORDER
            ),
            "comment": (
                "The paper reports five mammalian orders. The Order column "
                "holds six values because one, Laurasiatheria, is a "
                "superorder. The rows are kept verbatim."
            ),
        },
        "counts": {
            "sites": len(sites),
            "hosts": len(hosts),
            "libraries": len(libraries),
            "viruses": len(viruses),
            "viruses_eligible": int(viruses["eligible"].sum()) if len(viruses) else 0,
            "detections_cells": len(detections),
            "detections_positive": int(positive.sum()),
            "detections_negative": int((~positive).sum()),
            "detections_unassessable": 0,
            "zero_fraction": float((~positive).mean()),
            "animals": float(np.nansum(pool_size.to_numpy())),
            "host_species": int(species.nunique()),
            "pool_size_missing": int(pool_size.isna().sum()),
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


def run_build_he2022(
    deposit_dir: str | Path,
    out_dir: str | Path,
    zoo_habitat: str = "unknown",
    mapping_config: str = "metadata_mapping",
    filters_config: str = "viral_filters",
) -> dict[str, Any]:
    """Build the canonical tables and write them, with a run record.

    Returns the same shape as ``run_build_xiang2026`` and
    ``run_build_xin2025`` — ``status`` and ``summary`` keys included — because
    ``sieve.harmonize.available`` reads every builder through one contract.
    """
    from sieve.core.io import write_json, write_table
    from sieve.core.run_record import RunRecord
    from sieve.core.schema import check_foreign_keys, validate_table

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    record = RunRecord(
        step="harmonize_he2022",
        params={"deposit_dir": str(deposit_dir),
                "zoo_habitat": zoo_habitat,
                "mapping_config": mapping_config,
                "filters_config": filters_config},
    )

    deposit = Path(deposit_dir)
    try:
        record.add_input(_find(deposit, LIBRARIES_FILE, "Table S1"),
                         role="deposit:Table S1")
        record.add_input(_find(deposit, MATRIX_FILE, "Table S2"),
                         role="deposit:Table S2")
        runinfo_paths = _find_runinfo(deposit)
        if not runinfo_paths:
            raise DepositError(
                f"No SRA RunInfo CSV under {deposit}; see load_deposit for the "
                "two commands that fetch it."
            )
        for path in runinfo_paths:
            record.add_input(path, role="deposit:runinfo")
    except DepositError as exc:
        record.error(str(exc))
        record.finish(out / "run_record_he2022.json", status="failed")
        raise

    built = build_he2022(
        deposit_dir,
        mapping_cfg=load_config(mapping_config),
        filters=load_config(filters_config),
        zoo_habitat=zoo_habitat,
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
    diag_path = write_json(diagnostics, out / "he2022_diagnostics.json")
    record.add_output(diag_path, role="diagnostics")

    status = "ok" if not schema_problems and not fk_problems else "warning"
    record.finish(out / "run_record_he2022.json", status=status)
    return {"tables": written, "diagnostics": str(diag_path),
            "status": status, "summary": built["diagnostics"]}
