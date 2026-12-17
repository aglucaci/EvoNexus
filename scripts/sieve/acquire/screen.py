"""Screen a candidate dataset for the three-state detection requirement.

Sieve's likelihood needs every library x lineage cell to be one of three
things:

    positive      the lineage was detected
    negative      the lineage was screened for, at adequate depth, and absent
    unassessable  the lineage was never screened, or screened below the floor

Most published virome supplements report only positives. A positives-only
table is not a smaller version of what Sieve needs — it is a different object,
because the cells it omits are exactly the ones that carry the information
about absence. Loading one and treating blanks as zeros would manufacture
negatives that nobody observed.

This module answers one question about a candidate file, mechanically and the
same way every time: **does this table distinguish a tested-and-absent cell
from a never-tested cell?** It is deliberately conservative. It reports what
it can see and says "undetermined" when it cannot see enough, because a false
"suitable" costs far more than a false "undetermined": the first sends a study
down a path that collapses months later, the second costs one manual look.

It does not judge a dataset's scientific quality, and a `suitable` verdict
means only that the file's *shape* permits a three-state response. Whether the
depth, habitat and host fields are trustworthy is a separate question that
harmonization and the QC gates ask.
"""

from __future__ import annotations

import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

__all__ = [
    "ArchiveError",
    "ScreenResult",
    "classify_layout",
    "screen_dataframe",
    "screen_path",
    "screen_report_markdown",
]

# Column names that suggest the table carries the covariates the detection
# model needs. Matched case-insensitively as substrings of a normalized name.
_DEPTH_HINTS = ("depth", "read", "spot", "librarysize", "totalbase", "nbase", "coverage")
_HABITAT_HINTS = ("habitat", "landuse", "setting", "environment", "site_type", "urban",
                  "rural", "residential", "agricultur")
_HOST_HINTS = ("host", "species", "taxon", "scientificname", "animal", "mammal")
_SAMPLE_HINTS = ("library", "sample", "run", "srr", "accession", "specimen", "individual",
                 "pool", "barcode")
_VIRUS_HINTS = ("virus", "viral", "votu", "lineage", "pathogen", "contig", "otu",
                "family", "genus", "taxa")
_VALUE_HINTS = ("rpm", "abundance", "count", "reads", "tpm", "fpkm", "copies",
                "detected", "presence", "positive", "value")
# A second, equally valid shape for constraint 2. A prevalence table does not
# lay out cells at all: each row says "k of n tested were positive", so the
# negatives are n - k and are explicit by construction. Review and surveillance
# tables take this form, and a matrix-only screener calls them annotation and
# throws away the one thing they are good for.
_POSITIVE_HINTS = ("positive", "npos", "detected", "cases", "infected")
_TESTED_HINTS = ("tested", "screened", "examined", "samples", "total", "nrats",
                 "ntested", "denominator", "sampled", "individuals")

# Values that mean "recorded as absent" rather than "not recorded".
_EXPLICIT_ABSENT = {"0", "0.0", "no", "n", "neg", "negative", "absent", "false", "-"}
# Values that mean "we have nothing here" — the cell carries no observation.
_BLANK = {"", "na", "n/a", "nan", "none", "null", "nd", "n.d.", ".", "?", "unknown"}


def _norm(name: Any) -> str:
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def _any_hint(name: Any, hints: tuple[str, ...]) -> bool:
    n = _norm(name)
    return any(h in n for h in hints)


def _matching_columns(columns, hints: tuple[str, ...]) -> list[str]:
    return [c for c in columns if _any_hint(c, hints)]


@dataclass
class ScreenResult:
    """What one candidate file turned out to be."""

    path: str
    sha256: str | None = None
    n_rows: int = 0
    n_cols: int = 0
    layout: str = "unknown"          # wide_matrix | long_detections | annotation_only | unknown
    verdict: str = "undetermined"    # suitable | unsuitable | undetermined
    reasons: list[str] = field(default_factory=list)
    # Evidence, kept as numbers so a human can disagree with the verdict.
    numeric_cells: int = 0
    explicit_zero_cells: int = 0
    blank_cells: int = 0
    positive_cells: int = 0
    zero_fraction: float | None = None
    all_zero_rows: int | None = None
    all_zero_cols: int | None = None
    blank_fraction: float | None = None
    has_depth_column: bool = False
    has_habitat_column: bool = False
    has_host_column: bool = False
    depth_columns: list[str] = field(default_factory=list)
    habitat_columns: list[str] = field(default_factory=list)
    host_columns: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def classify_layout(df: pd.DataFrame) -> tuple[str, dict[str, Any]]:
    """Decide whether a frame is a wide matrix, long detections, or neither.

    A *wide matrix* has one row per viral lineage (or per sample) and a large
    block of numeric columns — the detection cells. A *long detections* table
    has one row per observed sample-virus pair, with a value column. Anything
    else is annotation: useful metadata, but it carries no detection cells and
    so cannot establish absence.
    """
    detail: dict[str, Any] = {}
    numeric = df.select_dtypes(include=[np.number])
    n_numeric = numeric.shape[1]
    detail["n_numeric_columns"] = n_numeric
    detail["n_columns"] = df.shape[1]

    sample_cols = _matching_columns(df.columns, _SAMPLE_HINTS)
    virus_cols = _matching_columns(df.columns, _VIRUS_HINTS)
    value_cols = _matching_columns(df.columns, _VALUE_HINTS)
    detail["sample_like_columns"] = sample_cols[:8]
    detail["virus_like_columns"] = virus_cols[:8]
    detail["value_like_columns"] = value_cols[:8]

    # A prevalence table carries its own denominator: one column counting the
    # positives and another counting how many were tested. That is checked
    # before the long/wide tests because such a table also looks "long", and
    # the denominator is the stronger signal — it makes the negatives
    # arithmetic rather than inferred.
    pos_cols = _matching_columns(df.columns, _POSITIVE_HINTS)
    tested_cols = _matching_columns(df.columns, _TESTED_HINTS)
    # "positive rate" / "prevalence (%)" is a derived percentage, not a count.
    pos_cols = [c for c in pos_cols if not _any_hint(c, ("rate", "prevalence", "percent"))]
    tested_cols = [c for c in tested_cols if c not in pos_cols]
    detail["positive_like_columns"] = pos_cols[:4]
    detail["tested_like_columns"] = tested_cols[:4]
    if pos_cols and tested_cols:
        return "denominator_table", detail

    # A long table names a sample, names a virus, and gives one value per row.
    if sample_cols and virus_cols and value_cols and n_numeric <= max(5, df.shape[1] // 3):
        return "long_detections", detail

    # Distinguishing a detection matrix from a covariate table is the one
    # judgement here that a naive "mostly numeric columns" rule gets wrong.
    # BtCN-Virome's `intestine.txt` has 22 numeric columns and is pure climate
    # and land-cover annotation; Xin et al.'s matrix has 653 and is the real
    # thing. The difference is not how many columns there are, it is what the
    # column *names* are: a matrix is indexed by samples, whose identifiers
    # share a naming skeleton (M2112DBH01, M2112DBH02, ...), while covariates
    # carry distinct semantic names (hurs10, pet10, sfcwind10, ...).
    numeric_names = list(numeric.columns)
    skeletons = {re.sub(r"[^a-z]", "", str(c).lower()) for c in numeric_names}
    distinct_ratio = len(skeletons) / len(numeric_names) if numeric_names else 1.0
    id_like = n_numeric >= 10 and distinct_ratio <= 0.5
    virus_like = (
        n_numeric >= 10
        and sum(_any_hint(c, _VIRUS_HINTS) for c in numeric_names) >= 0.5 * n_numeric
    )
    detail["numeric_name_distinct_ratio"] = round(distinct_ratio, 3)
    detail["columns_look_like_sample_ids"] = bool(id_like)
    detail["columns_look_like_virus_names"] = bool(virus_like)

    if (id_like or virus_like) and n_numeric >= 0.5 * df.shape[1]:
        return "wide_matrix", detail

    # Few numeric columns, each separately named: annotation, not cells.
    if n_numeric <= 25:
        return "annotation_only", detail

    # Many numeric columns whose names say nothing either way. Refusing to
    # guess here is the point: a wrong "wide_matrix" would hand the zero-rate
    # test a covariate table and produce a confident, meaningless verdict.
    return "unknown", detail


def _cell_census(block: pd.DataFrame) -> tuple[int, int, int, int]:
    """Count (numeric, explicit zero, blank, positive) cells in a block."""
    total = int(block.size)
    if total == 0:
        return 0, 0, 0, 0
    as_str = block.astype(object).map(
        lambda v: "" if v is None else str(v).strip().lower()
    )
    blank = int(as_str.isin(_BLANK).to_numpy().sum())
    numeric = block.apply(pd.to_numeric, errors="coerce")
    zeros = int((numeric.to_numpy() == 0).sum())
    explicit_zero = int(as_str.isin(_EXPLICIT_ABSENT).to_numpy().sum())
    # A numeric 0.0 is an explicit zero even when it is not spelled "0".
    explicit_zero = max(explicit_zero, zeros)
    positive = int((numeric.to_numpy() > 0).sum())
    return total, explicit_zero, blank, positive


def screen_dataframe(df: pd.DataFrame, path: str = "<frame>") -> ScreenResult:
    """Screen one already-loaded table."""
    res = ScreenResult(path=path, n_rows=int(df.shape[0]), n_cols=int(df.shape[1]))
    if df.empty:
        res.verdict = "unsuitable"
        res.reasons.append("the table is empty")
        return res

    layout, detail = classify_layout(df)
    res.layout = layout
    res.notes.append(json.dumps(detail, default=str))

    res.depth_columns = _matching_columns(df.columns, _DEPTH_HINTS)
    res.habitat_columns = _matching_columns(df.columns, _HABITAT_HINTS)
    res.host_columns = _matching_columns(df.columns, _HOST_HINTS)
    res.has_depth_column = bool(res.depth_columns)
    res.has_habitat_column = bool(res.habitat_columns)
    res.has_host_column = bool(res.host_columns)

    if layout == "denominator_table":
        detail_obj = detail
        pos_col = (detail_obj.get("positive_like_columns") or [None])[0]
        tested_col = (detail_obj.get("tested_like_columns") or [None])[0]
        pos = pd.to_numeric(df[pos_col], errors="coerce") if pos_col else pd.Series(dtype=float)
        tested = pd.to_numeric(df[tested_col], errors="coerce") if tested_col else pd.Series(dtype=float)
        usable = pos.notna() & tested.notna() & (tested > 0)
        n_usable = int(usable.sum())
        res.numeric_cells = n_usable
        res.positive_cells = int((pos[usable] > 0).sum())
        res.explicit_zero_cells = int((pos[usable] == 0).sum())
        res.zero_fraction = (
            round(res.explicit_zero_cells / n_usable, 4) if n_usable else None
        )
        over = int((pos[usable] > tested[usable]).sum())
        if n_usable == 0:
            res.verdict = "unsuitable"
            res.reasons.append(
                f"columns '{pos_col}' and '{tested_col}' look like a positives/tested "
                "pair, but no row has both as numbers with a denominator above zero"
            )
        elif over:
            res.verdict = "undetermined"
            res.reasons.append(
                f"{over} of {n_usable} rows report more positives than animals "
                f"tested, so '{pos_col}' and '{tested_col}' are probably not the "
                "pair they appear to be; read the table before trusting it"
            )
        else:
            res.verdict = "suitable"
            res.reasons.append(
                f"{n_usable} rows give positives out of a stated denominator "
                f"('{pos_col}' of '{tested_col}'), {res.explicit_zero_cells} of them "
                "with zero positives. Negatives are arithmetic here, not inferred."
            )
            res.notes.append(
                "GRAIN WARNING: a denominator table is aggregate. Each row is a "
                "published study or stratum, not a library x lineage cell, so these "
                "rows belong in a prior or an external check — never stacked into "
                "the same likelihood as library-level rows."
            )
        return res

    if layout == "wide_matrix":
        block = df.select_dtypes(include=[np.number])
        total, zeros, blanks, positive = _cell_census(block)
        res.numeric_cells = total
        res.explicit_zero_cells = zeros
        res.blank_cells = blanks
        res.positive_cells = positive
        res.zero_fraction = round(zeros / total, 4) if total else None
        res.blank_fraction = round(blanks / total, 4) if total else None

        if total == 0:
            res.verdict = "unsuitable"
            res.reasons.append("no numeric detection cells")
        elif zeros == 0:
            res.verdict = "unsuitable"
            res.reasons.append(
                "no explicit zeros: every cell is a positive value, so the table "
                "records detections only and cannot distinguish tested-and-absent "
                "from never-tested"
            )
        elif res.zero_fraction is not None and res.zero_fraction >= 0.50:
            numeric = block.apply(pd.to_numeric, errors="coerce").fillna(0.0)
            res.all_zero_rows = int((numeric.to_numpy().sum(axis=1) == 0).sum())
            res.all_zero_cols = int((numeric.to_numpy().sum(axis=0) == 0).sum())
            if res.all_zero_rows == 0 and res.all_zero_cols == 0:
                # Every row and every column holds at least one positive. In a
                # sparse matrix that is not what an unconditioned sample set
                # looks like: screening a real panel leaves some samples with
                # nothing in them. Its absence means the rows were probably
                # selected *because* they had a detection, which makes the
                # zeros conditional on the response the model is trying to
                # estimate. The within-row zeros may be real; the row set is
                # the problem.
                res.verdict = "undetermined"
                res.reasons.append(
                    f"{res.zero_fraction:.1%} of cells are zero, but no row and no "
                    "column is entirely zero. A screened panel normally leaves some "
                    "samples with no detection at all, so this looks like a matrix "
                    "restricted to samples that had at least one hit — which makes "
                    "the zeros conditional on the outcome. Check the row set against "
                    "the full library list before using it"
                )
            else:
                res.verdict = "suitable"
                res.reasons.append(
                    f"{zeros:,} of {total:,} cells ({res.zero_fraction:.1%}) are "
                    "explicit zeros against a common panel, so absence is recorded "
                    "rather than inferred from omission"
                )
                res.reasons.append(
                    f"{res.all_zero_rows} rows and {res.all_zero_cols} columns are "
                    "entirely zero, which is what an unconditioned sample set looks "
                    "like: some samples were screened and nothing was found"
                )
        else:
            res.verdict = "undetermined"
            res.reasons.append(
                f"only {res.zero_fraction:.1%} of cells are zero, which is low for a "
                "screened panel; the table may be a filtered subset rather than a "
                "full matrix — check how it was built before relying on its zeros"
            )

    elif layout == "long_detections":
        res.verdict = "unsuitable"
        res.reasons.append(
            "one row per observed sample-virus pair. A long table lists what was "
            "found; the cells it omits are ambiguous between absent and never "
            "tested, so it cannot supply negatives on its own"
        )
        res.notes.append(
            "A long table becomes usable only with a separate, explicit record of "
            "which samples were screened for which lineages at what depth."
        )

    elif layout == "annotation_only":
        res.verdict = "unsuitable"
        res.reasons.append(
            "no block of detection cells; this is sample or site annotation, not a "
            "detection table"
        )

    else:
        res.verdict = "undetermined"
        res.reasons.append("layout not recognised; inspect by hand")

    # Covariates are reported whatever the verdict: a suitable matrix that
    # carries no depth still needs depth joined from somewhere before it can
    # be modelled, and that is worth knowing at screening time.
    missing = [n for n, ok in (("depth", res.has_depth_column),
                               ("habitat", res.has_habitat_column),
                               ("host species", res.has_host_column)) if not ok]
    if missing:
        res.notes.append("not in this file: " + ", ".join(missing))
    return res


def _read_jats_tables(path: Path) -> dict[str, pd.DataFrame]:
    """Pull the tables out of a JATS XML full text, keyed by table number.

    Some of the most useful evidence is published in an article's own tables
    rather than in a supplementary file — a systematic review's prevalence
    tables, for instance, where Europe PMC reports no supplement at all. The
    XML is parsed rather than scraped so that a markup change breaks loudly.
    """
    import xml.etree.ElementTree as ET

    def text_of(node: ET.Element) -> str:
        return re.sub(r"\s+", " ", "".join(node.itertext())).strip()

    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as exc:
        raise ValueError(f"{path.name} is not parseable XML: {exc}") from exc

    frames: dict[str, pd.DataFrame] = {}
    for i, wrap in enumerate(root.iter("table-wrap"), start=1):
        rows = [[text_of(cell) for cell in row if cell.tag in {"td", "th"}]
                for row in wrap.iter("tr")]
        rows = [r for r in rows if any(c for c in r)]
        if len(rows) < 2:
            continue
        header, body = rows[0], rows[1:]
        width = len(header)
        body = [r[:width] + [""] * (width - len(r)) for r in body]
        # A duplicated header name would make column lookup ambiguous.
        seen: dict[str, int] = {}
        cols = []
        for name in header:
            name = name or f"col{len(cols)}"
            if name in seen:
                seen[name] += 1
                name = f"{name}.{seen[name]}"
            else:
                seen[name] = 0
            cols.append(name)
        frame = pd.DataFrame(body, columns=cols)
        for col in frame.columns:
            # errors="ignore" is deprecated, so convert only where it works.
            converted = pd.to_numeric(frame[col], errors="coerce")
            if converted.notna().any():
                frame[col] = converted
        frames[f"table{i}"] = frame
    if not frames:
        raise ValueError(f"{path.name} holds no <table-wrap> elements")
    return frames


def _read_any(path: Path, sheet: str | int | None = None) -> dict[str, pd.DataFrame]:
    """Load a tabular file into one or more frames, keyed by sheet or stem."""
    suffix = path.suffix.lower()
    if suffix == ".xml":
        return _read_jats_tables(path)
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        book = pd.read_excel(path, sheet_name=sheet if sheet is not None else None)
        if isinstance(book, pd.DataFrame):
            return {str(sheet): book}
        return {str(k): v for k, v in book.items()}
    if suffix in {".tsv", ".tab"}:
        return {path.stem: pd.read_csv(path, sep="\t", low_memory=False)}
    if suffix in {".txt"}:
        # Published .txt tables are usually tab- or whitespace-delimited.
        return {path.stem: pd.read_csv(path, sep=None, engine="python")}
    return {path.stem: pd.read_csv(path, low_memory=False)}


def screen_path(path: str | Path, sheet: str | int | None = None) -> list[ScreenResult]:
    """Screen a file, or every tabular file in a directory.

    Returns one result per frame. A workbook yields one result per sheet,
    because a supplement often puts the detection matrix on one sheet and
    sample annotation on another.
    """
    from sieve.core.io import sha256_file

    p = Path(path)
    if p.is_dir():
        results: list[ScreenResult] = []
        for child in sorted(p.rglob("*")):
            if child.is_file() and child.suffix.lower() in {
                ".csv", ".tsv", ".tab", ".txt", ".xlsx", ".xlsm", ".xls", ".xml"
            }:
                results.extend(screen_path(child, sheet))
        return results

    if not p.exists():
        return [ScreenResult(path=str(p), verdict="undetermined",
                             reasons=[f"no file at {p}"])]

    digest = sha256_file(p)
    out: list[ScreenResult] = []
    try:
        frames = _read_any(p, sheet)
    except Exception as exc:  # a malformed supplement is data, not a bug
        return [ScreenResult(path=str(p), sha256=digest, verdict="undetermined",
                             reasons=[f"could not parse: {type(exc).__name__}: {exc}"])]

    for name, frame in frames.items():
        label = f"{p}::{name}" if len(frames) > 1 else str(p)
        res = screen_dataframe(frame, label)
        res.sha256 = digest
        out.append(res)
    return out


def screen_report_markdown(results: list[ScreenResult]) -> str:
    """Render a screening run as a table plus the reasoning behind each verdict."""
    order = {"suitable": 0, "undetermined": 1, "unsuitable": 2}
    ranked = sorted(results, key=lambda r: (order.get(r.verdict, 3), r.path))

    lines = [
        "# Constraint-2 screening",
        "",
        "Does each candidate table distinguish a **tested-and-absent** cell from a",
        "**never-tested** one? A table that cannot is not a smaller version of what",
        "Sieve needs; it is a different object, because the omitted cells are exactly",
        "the ones carrying the information about absence.",
        "",
        "| File | Layout | Rows x Cols | Zeros | Verdict |",
        "| --- | --- | --- | --- | --- |",
    ]
    for r in ranked:
        zf = "—" if r.zero_fraction is None else f"{r.zero_fraction:.1%}"
        name = Path(r.path).name if "::" not in r.path else r.path.split("/")[-1]
        lines.append(
            f"| `{name}` | {r.layout} | {r.n_rows:,} x {r.n_cols:,} | {zf} | "
            f"**{r.verdict}** |"
        )

    lines += ["", "## Why", ""]
    for r in ranked:
        name = Path(r.path).name if "::" not in r.path else r.path.split("/")[-1]
        lines.append(f"### `{name}` — {r.verdict}")
        for reason in r.reasons:
            lines.append(f"- {reason}")
        flags = []
        if r.has_depth_column:
            flags.append(f"depth ({', '.join(r.depth_columns[:3])})")
        if r.has_habitat_column:
            flags.append(f"habitat ({', '.join(r.habitat_columns[:3])})")
        if r.has_host_column:
            flags.append(f"host ({', '.join(r.host_columns[:3])})")
        lines.append(f"- Covariates present: {', '.join(flags) if flags else 'none found'}")
        if r.sha256:
            lines.append(f"- `sha256:{r.sha256[:16]}…`")
        lines.append("")

    lines += [
        "## What a verdict does and does not mean",
        "",
        "`suitable` means the file's **shape** permits a three-state response. It is",
        "not a judgement about the data's quality, and it does not promise that the",
        "zeros were produced by screening every listed lineage in every listed sample",
        "at adequate depth. Confirm that in the source paper's methods before",
        "modelling: a matrix filtered to lineages that appeared somewhere has zeros",
        "that look explicit but are conditioned on detection elsewhere.",
        "",
        "`unsuitable` is a statement about this file only. A positives-only table",
        "becomes usable when paired with a separate, explicit record of what was",
        "screened — which is why the registry keeps rejected sources rather than",
        "deleting them.",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Driving a whole survey from the candidate registry
# ---------------------------------------------------------------------------

#: Statuses whose artifacts the scan will try to retrieve. Everything else is
#: reported from the registry without a network call — `blocked` in particular,
#: because those hosts refuse automated retrieval and that is to be respected
#: rather than worked around.
#: `unsuitable_as_retrieved` belongs here precisely because it means part of
#: the deposit could not be retrieved: leaving it out would make a status whose
#: whole purpose is "try again when the tooling allows" the one status the scan
#: refuses to retry.
#: `suitable_after_repair` is likewise fetchable: the screener will still call
#: the published file unsuitable, which is correct — the suitability lives in
#: the repair recorded beside it, not in the file as deposited.
_FETCHABLE = {"reachable", "verified_suitable", "verified_unsuitable",
              "unsuitable_as_retrieved", "suitable_after_repair"}


class ArchiveError(RuntimeError):
    """An archive was retrieved but could not be expanded here."""


def _looks_like_html(path: Path) -> bool:
    """True when a file's first bytes are an HTML document."""
    try:
        head = path.open("rb").read(512).lstrip().lower()
    except OSError:
        return False
    return head.startswith((b"<!doctype html", b"<html", b"<!--"))


def _expand_archive(path: Path, dest: Path) -> list[Path]:
    """Expand a downloaded archive into `dest`, returning the files written.

    Archives from third parties are untrusted: members that escape the
    destination are dropped rather than written, and nothing is executed.
    """
    import shutil
    import subprocess
    import tarfile
    import zipfile

    dest.mkdir(parents=True, exist_ok=True)
    suffix = path.suffix.lower()

    def _safe(members, root: Path):
        for m in members:
            target = (root / m).resolve()
            if root.resolve() in target.parents or target == root.resolve():
                yield m

    if suffix == ".zip":
        with zipfile.ZipFile(path) as zf:
            names = list(_safe(zf.namelist(), dest))
            zf.extractall(dest, members=names)
    elif suffix in {".tar", ".gz", ".tgz", ".bz2"} or path.name.endswith(".tar.gz"):
        with tarfile.open(path) as tf:
            tf.extractall(dest, filter="data")
    elif suffix == ".rar":
        exe = shutil.which("unar") or shutil.which("unrar") or shutil.which("7z")
        if not exe:
            raise ArchiveError("no RAR tool found (install `unar`)")
        cmd = ([exe, "-f", "-o", str(dest), str(path)] if exe.endswith("unar")
               else [exe, "x", "-y", f"-o{dest}", str(path)])
        proc = subprocess.run(cmd, check=False, capture_output=True, timeout=900)
        out = (proc.stdout + proc.stderr).decode("utf-8", errors="replace")
        # 7z lists RAR5 entries happily and then writes every one as zero bytes
        # when it lacks the codec. Exit status alone does not catch it, so the
        # emptiness is checked directly: a silent zero-byte extraction would
        # otherwise surface downstream as "could not parse", which points at
        # the data when the problem is the tool.
        if "Unsupported Method" in out or "Cannot open" in out:
            raise ArchiveError(
                f"{Path(exe).name} cannot decode this archive (likely RAR5): "
                + "; ".join(line for line in out.splitlines()
                            if "ERROR" in line)[:300]
            )
    else:
        return []

    written = [p for p in dest.rglob("*") if p.is_file()]
    if written and all(p.stat().st_size == 0 for p in written):
        raise ArchiveError(
            f"{len(written)} files extracted, every one zero bytes: the archive "
            "tool reported success but decoded nothing"
        )
    return written


def scan_candidates(
    cfg: dict[str, Any],
    out_dir: str | Path,
    client: Any = None,
    only: list[str] | None = None,
    offline: bool = False,
) -> dict[str, Any]:
    """Retrieve and screen every fetchable candidate in the registry.

    Returns a summary dict. Each candidate gets its own directory under
    `out_dir/raw/<name>/`, so one untrusted deposit can never overwrite
    another's files, and the per-artifact checksum is recorded.
    """
    from sieve.core.io import sha256_file

    out = Path(out_dir)
    (out / "raw").mkdir(parents=True, exist_ok=True)
    candidates = cfg.get("candidates") or {}
    summary: dict[str, Any] = {"candidates": {}, "results": [], "skipped": []}

    for name, spec in candidates.items():
        if only and name not in only:
            continue
        status = str(spec.get("status", "unknown"))
        entry: dict[str, Any] = {
            "status": status,
            "title": spec.get("title"),
            "urban_arm": spec.get("urban_arm"),
            "wild_arm": spec.get("wild_arm"),
            "habitat_axis": spec.get("habitat_axis"),
        }
        if spec.get("rejected_because"):
            entry["rejected_because"] = " ".join(str(spec["rejected_because"]).split())

        artifacts = spec.get("artifacts") or []
        if status not in _FETCHABLE or not artifacts:
            entry["action"] = "not retrieved"
            entry["reason"] = (
                "host refuses automated retrieval" if status == "blocked"
                else "no retrievable artifact declared" if not artifacts
                else f"status is '{status}'"
            )
            summary["skipped"].append(name)
            summary["candidates"][name] = entry
            continue

        dest = out / "raw" / name
        dest.mkdir(parents=True, exist_ok=True)
        fetched: list[dict[str, Any]] = []

        for art in artifacts:
            url, fname = art.get("url"), art.get("name")
            if not url or not fname:
                continue
            target = dest / fname
            if offline and not target.exists():
                fetched.append({"name": fname, "status": "skipped", "reason": "offline"})
                continue
            if not target.exists():
                if client is None:
                    fetched.append({"name": fname, "status": "skipped",
                                    "reason": "no http client supplied"})
                    continue
                try:
                    client.download(url, target)
                except Exception as exc:  # a refusing host is data
                    fetched.append({"name": fname, "status": "unavailable",
                                    "error": f"{type(exc).__name__}: {exc}"})
                    continue
            if _looks_like_html(target) and target.suffix.lower() not in {".html", ".htm"}:
                # A reCAPTCHA or "preparing to download" page served with a data
                # filename. Keeping it would put a challenge page into the
                # screener and report a parse failure, which reads as a problem
                # with the dataset rather than with access to it.
                target.unlink(missing_ok=True)
                fetched.append({"name": fname, "status": "blocked",
                                "reason": "host returned an HTML page, not the file "
                                          "(bot challenge or interstitial)"})
                continue
            rec = {"name": fname, "status": "ok",
                   "bytes": target.stat().st_size, "sha256": sha256_file(target)}
            if target.suffix.lower() in {".zip", ".rar", ".tar", ".gz", ".tgz"}:
                expanded = dest / f"{target.stem}_expanded"
                try:
                    written = _expand_archive(target, expanded)
                    rec["expanded_files"] = len(written)
                except ArchiveError as exc:
                    # A half-done extraction leaves zero-byte files that would
                    # then be screened and reported as unreadable tables,
                    # blaming the dataset for a missing codec.
                    import shutil as _shutil
                    _shutil.rmtree(expanded, ignore_errors=True)
                    rec["status"] = "unexpanded"
                    rec["error"] = str(exc)
            fetched.append(rec)

        entry["artifacts"] = fetched
        results = screen_path(dest)
        # Archives themselves are not tables; only screen what came out of them.
        results = [r for r in results if not r.path.endswith((".rar", ".zip", ".tar"))]
        entry["verdicts"] = sorted({r.verdict for r in results}) or ["nothing screened"]
        entry["action"] = "screened"
        summary["candidates"][name] = entry
        summary["results"].extend(results)

    suitable = [r for r in summary["results"] if r.verdict == "suitable"]
    summary["n_screened"] = len(summary["results"])
    summary["n_suitable"] = len(suitable)
    return summary


def scan_report_markdown(summary: dict[str, Any], cfg: dict[str, Any]) -> str:
    """Render a whole survey: the registry's reasoning plus the file verdicts."""
    lines = [
        "# Urban rodent dataset scan",
        "",
        "Which published rodent virome datasets can supply a **three-state**",
        "detection response — detected, tested-and-absent, never-tested?",
        "",
        "## Candidates",
        "",
        "| Dataset | Urban arm | Comparison arm | Status | Verdicts |",
        "| --- | --- | --- | --- | --- |",
    ]

    def _arm(v):
        return {True: "yes", False: "no", None: "—"}.get(v, str(v))

    for name, e in summary.get("candidates", {}).items():
        verdicts = ", ".join(e.get("verdicts", [])) or "—"
        lines.append(
            f"| `{name}` | {_arm(e.get('urban_arm'))} | {_arm(e.get('wild_arm'))} | "
            f"{e.get('status')} | {verdicts} |"
        )

    lines += ["", "## Not retrieved", ""]
    any_skipped = False
    for name, e in summary.get("candidates", {}).items():
        if e.get("action") == "not retrieved":
            any_skipped = True
            lines.append(f"- **{name}** — {e.get('reason')}")
            if e.get("rejected_because"):
                lines.append(f"  - {e['rejected_because']}")
    if not any_skipped:
        lines.append("- Everything declared fetchable was retrieved.")

    lines += [
        "",
        "## File-level screening",
        "",
        screen_report_markdown(summary.get("results", [])).split("\n", 1)[1].lstrip("\n"),
    ]

    controls = cfg.get("controls") or {}
    if controls:
        lines += [
            "",
            "## Controls",
            "",
            "Each scan screens a known-suitable and a known-unsuitable dataset. If",
            "either stops behaving as recorded, the screener has regressed and the",
            "rest of this report should not be trusted.",
            "",
        ]
        for role, c in controls.items():
            lines.append(f"- **{role}**: `{c.get('name')}` expects "
                         f"`{c.get('expect')}` — {c.get('note', '')}")
    return "\n".join(lines)
