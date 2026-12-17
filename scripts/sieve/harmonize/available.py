"""Harmonize every suitable deposit that is actually on disk.

One entry point for the question "what can I model right now?". It runs each
dataset-specific builder whose deposit it can find, writes that dataset's
canonical tables, and reports — per dataset — how many cells it contributes
and whether it can reach the primary habitat contrast at all.

The reporting matters as much as the building. The three suitable datasets
fail in three different directions. Xin et al. has 2,408 unpooled libraries
and no habitat label at any level. Xiang et al. has habitat and 68 pooled
libraries, and is the only one whose arms are the declared ones. He et al.
has 239 pooled libraries and two real habitat arms, but they are agricultural
and wild — a different estimand, not more of the same. A combined run that
printed one cell count would make all this look like a single large study.
Every report this module writes therefore separates *cells harmonized* from
*cells that can reach the contrast*, and `reaches_contrast` means the
**declared** contrast, never "has a habitat variable".

Combining is offered but is not the default. The canonical IDs are namespaced
by dataset, so concatenation is safe mechanically; what is not safe is
forgetting that a pooled library and an unpooled one are different units.
``--combine`` writes the union and says plainly which part of it is inert for
the primary estimand.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

CANONICAL_TABLES = ("sites", "hosts", "libraries", "viruses", "detections")


def _xiang_builder(deposit: str | Path, out: str | Path) -> dict[str, Any]:
    from sieve.harmonize.xiang2026 import run_build_xiang2026
    return run_build_xiang2026(deposit, out)


def _xin_builder(deposit: str | Path, out: str | Path) -> dict[str, Any]:
    from sieve.harmonize.xin2025 import run_build_xin2025
    return run_build_xin2025(deposit, out)


def _xiang_probe(deposit: Path) -> bool:
    from sieve.harmonize.xiang2026 import OTU_FILE, DepositError, _find
    try:
        _find(deposit, OTU_FILE)
    except DepositError:
        return False
    return True


def _xin_probe(deposit: Path) -> bool:
    from sieve.harmonize.xin2025 import MATRIX_FILE, DepositError, _find
    try:
        _find(deposit, MATRIX_FILE)
    except DepositError:
        return False
    return True


def _he_builder(deposit: str | Path, out: str | Path) -> dict[str, Any]:
    from sieve.harmonize.he2022 import run_build_he2022
    return run_build_he2022(deposit, out)


def _he_probe(deposit: Path) -> bool:
    """Both spreadsheets *and* RunInfo, because depth is not optional here.

    The He deposit publishes RPM without its denominator, so read depth has
    to come from SRA RunInfo. A probe that accepted the spreadsheets alone
    would let `discover` claim the deposit and then fail inside the build,
    which reads as a broken builder rather than an incomplete download.
    """
    from sieve.harmonize.he2022 import (
        LIBRARIES_FILE,
        MATRIX_FILE,
        DepositError,
        _find,
        _find_runinfo,
    )
    try:
        _find(deposit, LIBRARIES_FILE, "Table S1")
        _find(deposit, MATRIX_FILE, "Table S2")
    except DepositError:
        return False
    return bool(_find_runinfo(deposit))


#: The datasets this pipeline knows how to harmonize, in the order a report
#: should list them. A dataset earns a place here only after `sieve screen`
#: says its response is three-state; see config/screening_candidates.yaml.
BUILDERS: dict[str, dict[str, Any]] = {
    "xiang2026_wuhan_shenzhen": {
        "title": "Xiang et al. 2026, Wuhan/Shenzhen",
        "build": _xiang_builder,
        "probe": _xiang_probe,
        "reaches_contrast": True,
        "note": "pooled libraries; the only deposit with a usable habitat arm",
    },
    "xin2025_guangdong": {
        "title": "Xin et al. 2025, Guangdong",
        "build": _xin_builder,
        "probe": _xin_probe,
        "reaches_contrast": False,
        "note": "unpooled and large, but publishes no habitat label at any level",
    },
    "he2022_game_animals": {
        "title": "He et al. 2022, game animals",
        "build": _he_builder,
        "probe": _he_probe,
        # False refers to the DECLARED primary contrast only. This deposit has
        # two real habitat arms; they are agricultural and wild, where the
        # primary estimand is settlement vs greenspace.
        "reaches_contrast": False,
        "note": ("239 pooled libraries with a captivity axis: it reaches an "
                 "agricultural-vs-wild contrast, which is a different "
                 "estimand from the declared one in viral_filters.yaml and "
                 "must not be pooled with it"),
    },
}


def discover(search_dirs: list[str | Path]) -> dict[str, Path]:
    """Find, for each known dataset, a directory holding its deposit.

    A directory is offered to every probe, and each probe looks for the one
    file only that dataset has. Subdirectories are searched, so pointing this
    at a single downloads folder is enough.
    """
    found: dict[str, Path] = {}
    for root in search_dirs:
        root = Path(root)
        if not root.is_dir():
            continue
        candidates = [root, *(c for c in sorted(root.rglob("*")) if c.is_dir())]
        for name, spec in BUILDERS.items():
            if name in found:
                continue
            for candidate in candidates:
                if spec["probe"](candidate):
                    found[name] = candidate
                    break
    return found


def harmonize_available(
    search_dirs: list[str | Path],
    out_dir: str | Path,
    combine: bool = False,
    filters_config: str = "viral_filters",
) -> dict[str, Any]:
    """Build every dataset found under ``search_dirs``."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    found = discover(search_dirs)

    results: dict[str, Any] = {}
    for name, spec in BUILDERS.items():
        if name not in found:
            results[name] = {"status": "not_found", "title": spec["title"]}
            continue
        target = out / name
        try:
            built = spec["build"](found[name], target)
        except Exception as exc:
            # One unreadable deposit must not cost the others their run.
            results[name] = {"status": "failed", "title": spec["title"],
                             "deposit": str(found[name]), "error": str(exc)}
            continue
        results[name] = {
            "status": built["status"],
            "title": spec["title"],
            "deposit": str(found[name]),
            "out_dir": str(target),
            "reaches_contrast": spec["reaches_contrast"],
            "note": spec["note"],
            "summary": built["summary"],
        }

    combined = None
    if combine:
        combined = _combine([r for r in results.values() if r.get("out_dir")], out / "combined")
    report = {
        "datasets": results,
        "combined": combined,
        "filters_config": filters_config,
    }
    return report


def _combine(built: list[dict[str, Any]], out: Path) -> dict[str, Any] | None:
    """Concatenate the canonical tables of every dataset that built."""
    from sieve.core.io import read_table, write_table

    if not built:
        return None
    out.mkdir(parents=True, exist_ok=True)
    counts: dict[str, int] = {}
    for table in CANONICAL_TABLES:
        frames = []
        for entry in built:
            matches = sorted(Path(entry["out_dir"]).glob(f"{table}.*"))
            if matches:
                frames.append(read_table(matches[0]))
        if not frames:
            continue
        merged = pd.concat(frames, ignore_index=True)
        write_table(merged, out / table)
        counts[table] = len(merged)

    inert = [e["title"] for e in built if not e.get("reaches_contrast")]
    return {
        "rows": counts,
        "datasets": [e["title"] for e in built],
        "inert_for_contrast": inert,
        "warning": (
            "Namespaced IDs make this concatenation safe to build, not safe to "
            "read as one study. Pooled and unpooled libraries are different "
            "units, and "
            + (", ".join(inert) if inert else "no dataset")
            + " contributes nothing to the primary habitat contrast."
        ),
    }


def report_markdown(report: dict[str, Any]) -> str:
    """A short, honest summary of what was harmonized."""
    lines = ["# Harmonized datasets", ""]
    any_built = False
    for name, entry in report["datasets"].items():
        title = entry.get("title", name)
        if entry["status"] == "not_found":
            lines.append(f"- **{title}** — deposit not found; nothing built.")
            continue
        if entry["status"] == "failed":
            lines.append(f"- **{title}** — FAILED: {entry['error']}")
            continue
        any_built = True
        s = entry["summary"]
        # The two builders name their counts differently; neither key is wrong,
        # so read both rather than making one of them rename its diagnostics.
        counts = s.get("counts") or {}
        cells = s.get("cells_total", counts.get("detections_cells"))
        assessable = s.get("cells_assessable")
        reach = "yes" if entry["reaches_contrast"] else "**no**"
        lines.append(f"- **{title}** — {entry['status']}; {cells} cells"
                     + (f", {assessable} assessable" if assessable is not None else "")
                     + f"; reaches the habitat contrast: {reach}")
        lines.append(f"  - {entry['note']}")
        lines.append(f"  - tables in `{entry['out_dir']}`")
    if not any_built:
        lines += ["", "No deposit was found. Each builder names the files it needs "
                  "and where to fetch them; run it directly to see that message."]
    combined = report.get("combined")
    if combined:
        lines += ["", "## Combined", "",
                  ", ".join(f"{k} {v}" for k, v in combined["rows"].items()),
                  "", combined["warning"]]
    return "\n".join(lines) + "\n"
