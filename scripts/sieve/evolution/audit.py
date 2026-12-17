"""The A3 feasibility audit.

Aim 3 asks whether viral lineages with broader host association carry
different evolutionary signatures. Whether that question is answerable at all
depends on how many lineages have enough independent homologous sequence
*and* enough distinct hosts — a fact about the data, not about the results.

So the audit runs before any selection test, and a prespecified rule in
``config/evolution.yaml`` turns its counts into one of two declared analysis
paths:

``A`` (eco-evolutionary)
    Enough eligible lineages. Selection analyses run as specified and become a
    substantive result.

``B`` (eco-phylogenetic)
    Too few. Selection inference is withheld, the evolutionary result is
    phylogenetic structure only, and the shortfall itself is reported as a
    finding about what cross-host evolutionary inference requires.

Writing the rule down in configuration, and evaluating it before the tests
run, is what stops Path B from becoming a post-hoc rescue of Path A.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

__all__ = ["a3_verdict", "audit_candidates", "host_breadth_table", "verdict_markdown"]

_NON_SPECIES = {"unknown", "mixed", "nan", "none", ""}


def host_breadth_table(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Distinct resolved bat host species per viral lineage, from positives.

    Columns: ``virus_id``, ``n_hosts``, ``n_positive_libraries``,
    ``host_metadata_complete`` (fraction of positive libraries whose host
    resolved to a named species).

    Pooled and unresolved libraries are counted in the denominator but never
    contribute a species, so a lineage seen only in mixed-species pools
    reports ``n_hosts = 0`` rather than an invented breadth.
    """
    detections = tables.get("detections")
    libraries = tables.get("libraries")
    hosts = tables.get("hosts")
    empty = pd.DataFrame(
        columns=["virus_id", "n_hosts", "n_positive_libraries", "host_metadata_complete"]
    )
    if detections is None or libraries is None or hosts is None or not len(detections):
        return empty

    pos = detections[detections["detection"] == "positive"]
    if not len(pos):
        return empty

    merged = (
        pos[["virus_id", "library_id"]]
        .merge(libraries[["library_id", "host_id"]], on="library_id", how="left")
        .merge(hosts[["host_id", "host_species_resolved"]], on="host_id", how="left")
    )
    species = merged["host_species_resolved"].astype(str).str.strip()
    merged = merged.assign(
        _named=~species.str.lower().isin(_NON_SPECIES),
        _species=species,
    )

    rows: list[dict[str, Any]] = []
    for virus_id, grp in merged.groupby("virus_id"):
        named = grp[grp["_named"]]
        n_libraries = int(grp["library_id"].nunique())
        rows.append(
            {
                "virus_id": str(virus_id),
                "n_hosts": int(named["_species"].nunique()),
                "n_positive_libraries": n_libraries,
                "host_metadata_complete": (
                    float(named["library_id"].nunique() / n_libraries) if n_libraries else 0.0
                ),
            }
        )
    return pd.DataFrame(rows)


def audit_candidates(
    selection_table: pd.DataFrame,
    tables: dict[str, pd.DataFrame],
) -> pd.DataFrame:
    """Per-candidate-lineage audit counts, before alignment.

    One row per lineage that cleared sequence selection, carrying the sequence
    counts from selection together with the host-side counts that decide
    whether a cross-host evolutionary comparison is even defined.
    """
    breadth = host_breadth_table(tables)
    if selection_table is None or not len(selection_table):
        return pd.DataFrame(
            columns=[
                "lineage", "family", "n_sequences", "median_length",
                "n_libraries_detected", "n_hosts", "n_positive_libraries",
                "host_metadata_complete",
            ]
        )
    audit = selection_table.merge(
        breadth, left_on="lineage", right_on="virus_id", how="left"
    ).drop(columns=["virus_id"], errors="ignore")
    for column, default in (
        ("n_hosts", 0),
        ("n_positive_libraries", 0),
        ("host_metadata_complete", 0.0),
    ):
        if column not in audit.columns:
            audit[column] = default
        audit[column] = audit[column].fillna(default)
    audit["n_hosts"] = audit["n_hosts"].astype(int)
    audit["n_positive_libraries"] = audit["n_positive_libraries"].astype(int)
    return audit


def a3_verdict(
    candidates: pd.DataFrame,
    gated: pd.DataFrame,
    cfg: dict[str, Any],
) -> tuple[dict[str, Any], pd.DataFrame]:
    """Apply the prespecified Path A / Path B rule.

    ``candidates`` is :func:`audit_candidates` output; ``gated`` is the
    per-lineage table produced by the gating pass, carrying
    ``selection_eligible``. A lineage counts toward Path A only if it passed
    the selection eligibility gate *and* meets the audit's host requirements.

    Returns ``(verdict, audit_table)``. They are returned separately, rather
    than the table living inside the verdict, so that the verdict is always
    JSON-serializable: it is written to ``a3_audit.json``, embedded in
    ``evolution_status.json`` and read back by the reporting layer, and a
    DataFrame hiding in it would break every one of those paths.
    """
    rules = cfg.get("a3_audit", {}) or {}
    min_lineages = int(rules.get("min_eligible_lineages", 8))
    min_hosts = int(rules.get("min_hosts_per_lineage", 2))
    min_meta = float(rules.get("min_host_metadata_complete", 0.0))
    on_path_b = str(rules.get("on_path_b", "withhold_selection"))

    audit = candidates.copy()
    if gated is not None and len(gated) and "lineage" in gated.columns:
        eligible_map = (
            gated.set_index("lineage")["selection_eligible"].fillna(False)
            if "selection_eligible" in gated.columns
            else pd.Series(dtype=bool)
        )
        audit["selection_eligible"] = (
            audit["lineage"].map(eligible_map).fillna(False).astype(bool)
            if len(eligible_map)
            else False
        )
    else:
        audit["selection_eligible"] = False

    if not len(audit):
        audit["meets_host_requirement"] = pd.Series(dtype=bool)
        audit["counts_toward_path_a"] = pd.Series(dtype=bool)
    else:
        audit["meets_host_requirement"] = (
            (audit["n_hosts"] >= min_hosts)
            & (audit["host_metadata_complete"] >= min_meta)
        )
        audit["counts_toward_path_a"] = (
            audit["selection_eligible"] & audit["meets_host_requirement"]
        )

    n_qualifying = int(audit["counts_toward_path_a"].sum()) if len(audit) else 0
    path = "A" if n_qualifying >= min_lineages else "B"

    shortfalls: dict[str, int] = {}
    if len(audit) and path == "B":
        shortfalls = {
            "failed_selection_gate": int((~audit["selection_eligible"]).sum()),
            "too_few_hosts": int((audit["n_hosts"] < min_hosts).sum()),
            "incomplete_host_metadata": int(
                (audit["host_metadata_complete"] < min_meta).sum()
            ) if min_meta > 0 else 0,
        }

    verdict = {
        "path": path,
        "run_selection": path == "A" or on_path_b == "run_and_label_underpowered",
        "on_path_b": on_path_b,
        "rule": {
            "min_eligible_lineages": min_lineages,
            "min_hosts_per_lineage": min_hosts,
            "min_host_metadata_complete": min_meta,
            "source": "config/evolution.yaml:a3_audit",
        },
        "counts": {
            # Lineages that cleared sequence selection, i.e. those with enough
            # homologous coding sequence to attempt phylogenetics at all. This
            # is NOT every lineage in the dataset: those dropped earlier are
            # recorded in `lineage_exclusions`, with the reason.
            "n_lineages_with_sequence": len(audit),
            "n_selection_eligible": int(audit["selection_eligible"].sum()) if len(audit) else 0,
            "n_meeting_host_requirement": (
                int(audit["meets_host_requirement"].sum()) if len(audit) else 0
            ),
            "n_qualifying": n_qualifying,
            "median_hosts_per_lineage_with_sequence": (
                float(np.median(audit["n_hosts"])) if len(audit) else None
            ),
        },
        "shortfalls": shortfalls,
        "qualifying_lineages": (
            sorted(audit.loc[audit["counts_toward_path_a"], "lineage"].astype(str))
            if len(audit) else []
        ),
        "interpretation": (
            "Path A: enough eligible lineages with multiple hosts. Selection "
            "analyses run as prespecified and may be reported as a substantive "
            "result."
            if path == "A"
            else (
                "Path B: too few eligible lineages with multiple hosts. "
                "Selection inference is "
                + ("withheld" if on_path_b == "withhold_selection" else "labelled underpowered")
                + "; the evolutionary result is phylogenetic structure only, and "
                "the shortfall is itself reported as a limit on what these data "
                "can support."
            )
        ),
    }
    return verdict, audit


def verdict_markdown(verdict: dict[str, Any]) -> str:
    """Human-readable audit report, written before any selection test runs."""
    counts = verdict["counts"]
    rule = verdict["rule"]
    lines = [
        "# A3 feasibility audit",
        "",
        "Prespecified in `config/evolution.yaml:a3_audit` and evaluated **before**",
        "any selection test is run. The counts below, not the selection results,",
        "decide which analysis path this run reports.",
        "",
        f"**Verdict: Path {verdict['path']}**",
        "",
        verdict["interpretation"],
        "",
        "## Rule",
        "",
        f"- At least **{rule['min_eligible_lineages']}** lineages must pass the",
        f"  selection eligibility gate with at least **{rule['min_hosts_per_lineage']}**",
        "  distinct resolved host species each"
        + (
            f", and host metadata at least {rule['min_host_metadata_complete']:.0%} complete."
            if rule["min_host_metadata_complete"] > 0
            else "."
        ),
        "",
        "## Counts",
        "",
        "| Quantity | Value |",
        "| --- | --- |",
        f"| Lineages with enough homologous sequence | {counts['n_lineages_with_sequence']} |",
        f"| ...of those, passed the selection eligibility gate | {counts['n_selection_eligible']} |",
        f"| ...of those, met the host requirement | {counts['n_meeting_host_requirement']} |",
        f"| **Qualifying (both)** | **{counts['n_qualifying']}** |",
        f"| Median hosts per lineage with sequence | "
        f"{counts['median_hosts_per_lineage_with_sequence']} |",
        "",
        "The first row counts lineages that cleared sequence selection, not every",
        "lineage in the dataset. Lineages dropped before that point — too few",
        "homologs, too short, or outside the focal families — are listed with",
        "their reason in `lineage_exclusions`.",
        "",
    ]
    if verdict["shortfalls"]:
        lines += [
            "## Where the lineages with sequence fell short",
            "",
            "| Reason | Lineages |",
            "| --- | --- |",
        ]
        labels = {
            "failed_selection_gate": "Failed the selection eligibility gate",
            "too_few_hosts": "Too few distinct host species",
            "incomplete_host_metadata": "Incomplete host metadata",
        }
        for key, value in verdict["shortfalls"].items():
            lines.append(f"| {labels.get(key, key)} | {value} |")
        lines.append("")
    if verdict["qualifying_lineages"]:
        lines += [
            "## Qualifying lineages",
            "",
            ", ".join(f"`{x}`" for x in verdict["qualifying_lineages"]),
            "",
        ]
    lines += [
        "## What this does not establish",
        "",
        "Passing the audit means a selection analysis is *defined*, not that its",
        "result demonstrates host adaptation. A lineage-wide dN/dS is not a",
        "measure of host switching; selection claims remain anchored to",
        "individual homologous genes and to the comparisons the topology",
        "supports.",
        "",
    ]
    return "\n".join(lines)
