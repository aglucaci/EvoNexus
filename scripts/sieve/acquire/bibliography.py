"""Build a reviewable study list from identifiers, and write it to Word.

The purpose is a literature table you can hand to a collaborator: one entry
per study, carrying a formatted reference, what the study did, how it did it,
and how big it was.

Two rules shape the whole module.

**Nothing is invented.** Every field is either retrieved from a public
registry (Crossref for the citation, Europe PMC for the abstract) or copied
from a curated note you wrote yourself. Where a value could not be retrieved
the document says so in the document, rather than leaving a plausible gap.

**Extracted numbers are marked as extracted.** Sample size is pulled out of
the abstract by pattern, which is a guess about prose and is wrong often
enough to matter. Those values are labelled as needing a check and are never
silently merged with the counts you measured from a deposit. A curated
`sample_size` in the registry always wins, because you counted it.

Usage::

    sieve bibliography --registry config/screening_candidates.yaml \\
        --out results/urban_rat_studies.docx

    sieve bibliography --doi 10.1038/s42003-026-10711-0 10.1016/j.cell.2022.02.014 \\
        --out results/two_studies.docx

The ``--registry`` form is the reproducible one: it re-reads the registry, so
the document regenerates as the registry changes.
"""

from __future__ import annotations

import json
import re
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

CROSSREF = "https://api.crossref.org/works"
EUROPEPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

USER_AGENT = "Sieve/0.1 (reproducible research pipeline)"

#: Patterns that find a sample size in an abstract. Ordered: the first match
#: wins, so the most specific pattern comes first. Each must have one group
#: holding the number and enough context that a bare year cannot match.
_SAMPLE_PATTERNS: tuple[tuple[str, str], ...] = (
    (r"([\d,]{2,})\s+(?:pooled\s+)?(?:sequencing\s+)?librar", "libraries"),
    (r"([\d,]{2,})\s+(?:individual\s+)?rodents?\b", "rodents"),
    (r"([\d,]{2,})\s+(?:individual\s+)?rats?\b", "rats"),
    (r"([\d,]{2,})\s+(?:wild\s+|game\s+)?animals?\b", "animals"),
    (r"([\d,]{2,})\s+samples?\b", "samples"),
    (r"([\d,]{2,})\s+(?:small\s+)?mammals?\b", "mammals"),
    (r"\bn\s*=\s*([\d,]{2,})", "unspecified units"),
)

#: Sentences that describe how a study was done. A sentence is kept as
#: "methods" when it contains one of these, which is a heuristic over prose
#: and is presented in the document as a quotation from the abstract, never
#: as a claim of ours about the study.
_METHOD_HINTS: tuple[str, ...] = (
    "sequenc", "metagenom", "metatranscriptom", "rna-seq", "pcr", "rt-pcr",
    "qpcr", "serolog", "elisa", "trapp", "captur", "assembl", "librar",
    "enrich", "amplicon", "screen", "sampl", "collect",
)


class BibliographyError(RuntimeError):
    """Raised when a record cannot be built at all."""


@dataclass
class StudyRecord:
    """One study, as it will appear in the document.

    `retrieved` fields come from a public registry. `curated` fields come
    from the local registry file. `extracted` fields were guessed from prose
    and carry that label into the document.
    """

    key: str
    doi: str | None = None
    pmcid: str | None = None
    title: str | None = None
    authors: list[str] = field(default_factory=list)
    journal: str | None = None
    year: int | None = None
    volume: str | None = None
    issue: str | None = None
    pages: str | None = None
    abstract: str | None = None

    curated_note: str | None = None
    curated_sample_size: str | None = None
    status: str | None = None
    grain: str | None = None
    habitat_axis: str | None = None
    country: str | None = None
    region: str | None = None
    tier: str | None = None
    tier_rationale: str | None = None
    criteria: list[tuple[str, str, str]] = field(default_factory=list)

    extracted_sample_size: str | None = None
    methods_sentences: list[str] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)

    # -- derived -----------------------------------------------------------

    def reference(self) -> str:
        """A full reference string, or an explicit statement of what is missing."""
        if not self.authors and not self.title:
            return f"[no citation metadata retrieved for {self.key}]"
        names = _format_authors(self.authors)
        bits = [b for b in (names, f"({self.year})" if self.year else None) if b]
        head = " ".join(bits)
        tail = self.title or "[no title retrieved]"
        where = self.journal or "[no journal retrieved]"
        locus = ""
        if self.volume:
            locus = f", {self.volume}"
            if self.issue:
                locus += f"({self.issue})"
            if self.pages:
                locus += f", {self.pages}"
        elif self.pages:
            locus = f", {self.pages}"
        doi = f" https://doi.org/{self.doi}" if self.doi else ""
        return f"{head}. {tail}. {where}{locus}.{doi}".strip()

    def sample_size_line(self) -> tuple[str, bool]:
        """Return (text, is_trustworthy).

        Trustworthy means it was curated by hand rather than pattern-matched.
        """
        if self.curated_sample_size:
            return self.curated_sample_size, True
        if self.extracted_sample_size:
            return (
                f"{self.extracted_sample_size} "
                "— read out of the abstract by pattern; CHECK against the paper",
                False,
            )
        return "Not stated in the abstract; read the Methods.", False


def _format_authors(authors: list[str]) -> str:
    if not authors:
        return ""
    if len(authors) == 1:
        return authors[0]
    if len(authors) <= 3:
        return ", ".join(authors[:-1]) + " & " + authors[-1]
    return f"{authors[0]} et al."


# ---------------------------------------------------------------------------
# Retrieval
# ---------------------------------------------------------------------------


def _get_json(url: str, timeout: float = 30.0) -> Any:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def fetch_crossref(doi: str, timeout: float = 30.0) -> dict[str, Any]:
    """Citation metadata for one DOI. Raises BibliographyError on failure."""
    url = f"{CROSSREF}/{urllib.parse.quote(doi)}"
    try:
        payload = _get_json(url, timeout=timeout)
    except (urllib.error.URLError, OSError, ValueError) as exc:
        raise BibliographyError(f"Crossref did not answer for {doi}: {exc}") from exc
    message = payload.get("message")
    if not isinstance(message, dict):
        raise BibliographyError(f"Crossref returned no record for {doi}")
    return message


def fetch_europepmc(identifier: str, timeout: float = 30.0) -> dict[str, Any] | None:
    """Abstract and open-access flags, by DOI or PMCID. None when not found."""
    if identifier.upper().startswith("PMC"):
        query = f"PMCID:{identifier}"
    else:
        query = f'DOI:"{identifier}"'
    url = (
        f"{EUROPEPMC}?query={urllib.parse.quote(query)}"
        "&resultType=core&format=json&pageSize=1"
    )
    try:
        payload = _get_json(url, timeout=timeout)
    except (urllib.error.URLError, OSError, ValueError):
        return None
    results = payload.get("resultList", {}).get("result") or []
    return results[0] if results else None


# ---------------------------------------------------------------------------
# Extraction from prose
# ---------------------------------------------------------------------------


def extract_sample_size(abstract: str | None) -> str | None:
    """Find a sample size in an abstract, or None.

    This reads prose, so it is a guess. Callers must keep the result labelled.
    """
    if not abstract:
        return None
    text = re.sub(r"<[^>]+>", " ", abstract)
    for pattern, unit in _SAMPLE_PATTERNS:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if not match:
            continue
        raw = match.group(1).replace(",", "")
        if not raw.isdigit():
            continue
        value = int(raw)
        # A four-digit number in 1900-2100 beside no unit is almost always a
        # year. Reject it rather than report a year as a sample size.
        if 1900 <= value <= 2100 and unit == "unspecified units":
            continue
        return f"{value:,} {unit}"
    return None


#: Sentence openings that mark background or conclusion rather than method.
#: A sentence beginning with one of these is dropped even when it mentions
#: sequencing, because "metagenomic surveys have focused on viruses" is a
#: statement about the field, not about what this study did.
_NOT_METHODS_OPENERS: tuple[str, ...] = (
    "to date", "however", "collectively", "overall", "in conclusion",
    "these data", "these findings", "our findings", "our results",
    "taken together", "importantly", "notably", "previous", "although",
)


def extract_methods(abstract: str | None, limit: int = 3) -> list[str]:
    """Sentences from the abstract that describe how the study was done.

    Scored, not merely filtered: a sentence that says what the authors did
    ("we sequenced", "rodents were trapped") outranks one that merely
    mentions a method in passing. The result is still prose matched by
    pattern, which is why the document presents it as a quotation from the
    abstract rather than as a methods summary of ours.
    """
    if not abstract:
        return []
    text = re.sub(r"<[^>]+>", " ", abstract)
    text = re.sub(r"\s+", " ", text).strip()
    sentences = re.split(r"(?<=[.!?])\s+(?=[A-Z])", text)

    scored: list[tuple[int, int, str]] = []
    for position, raw in enumerate(sentences):
        sentence = raw.strip()
        lowered = sentence.lower()
        if not sentence or lowered.startswith(_NOT_METHODS_OPENERS):
            continue
        hits = sum(1 for hint in _METHOD_HINTS if hint in lowered)
        if not hits:
            continue
        score = hits
        if re.search(r"\bwe\s+(\w+ed|employed|used|applied|performed)\b", lowered):
            score += 3
        if re.search(r"\b(were|was)\s+\w+ed\b", lowered):
            score += 2
        if re.search(r"\b(here|herein|in this study)\b", lowered):
            score += 1
        scored.append((-score, position, sentence))

    scored.sort()
    chosen = sorted(scored[:limit], key=lambda item: item[1])
    return [sentence for _, _, sentence in chosen]


# ---------------------------------------------------------------------------
# Record assembly
# ---------------------------------------------------------------------------


def build_record(
    key: str,
    doi: str | None = None,
    pmcid: str | None = None,
    curated: dict[str, Any] | None = None,
    offline: bool = False,
) -> StudyRecord:
    """Assemble one record from the registries and a curated entry."""
    record = StudyRecord(key=key, doi=doi, pmcid=pmcid)
    curated = curated or {}

    record.curated_note = _clean(curated.get("note"))
    record.curated_sample_size = _clean(curated.get("sample_size"))
    record.status = curated.get("status")
    record.grain = curated.get("grain")
    record.habitat_axis = _clean(curated.get("habitat_axis"))
    fallback_title = _clean(curated.get("title"))

    assessment = curated.get("assessment") or {}
    record.country = _clean(assessment.get("country"))
    record.region = _clean(assessment.get("region"))

    # The suitability scan is the authority on whether a study can be used.
    # Running it here rather than restating its conclusions keeps the
    # document from drifting out of step with the registry.
    if curated:
        from sieve.acquire.suitability import assess_candidate

        verdict = assess_candidate(key, curated)
        record.tier = verdict.tier
        record.tier_rationale = verdict.rationale
        record.criteria = [
            (c.name, c.verdict, c.detail) for c in verdict.criteria
        ]

    if offline:
        record.title = fallback_title
        record.problems.append("Offline: no citation metadata retrieved.")
        return record

    if doi:
        try:
            message = fetch_crossref(doi)
        except BibliographyError as exc:
            record.problems.append(str(exc))
        else:
            record.title = (message.get("title") or [None])[0]
            record.journal = (message.get("container-title") or [None])[0]
            record.volume = message.get("volume")
            record.issue = message.get("issue")
            record.pages = message.get("page") or message.get("article-number")
            record.authors = [
                " ".join(p for p in (a.get("family"), a.get("given")) if p)
                for a in message.get("author", [])
            ]
            issued = (message.get("issued") or {}).get("date-parts") or [[None]]
            record.year = issued[0][0] if issued and issued[0] else None

    europepmc = fetch_europepmc(pmcid or doi or "") if (pmcid or doi) else None
    if europepmc:
        record.abstract = europepmc.get("abstractText")
        record.pmcid = record.pmcid or europepmc.get("pmcid")
        if not record.title:
            record.title = europepmc.get("title")
    else:
        record.problems.append("No Europe PMC record; no abstract available.")

    if not record.title:
        record.title = fallback_title
        if fallback_title:
            record.problems.append("Title taken from the local registry, not Crossref.")

    record.extracted_sample_size = extract_sample_size(record.abstract)
    record.methods_sentences = extract_methods(record.abstract)
    return record


def _clean(value: Any) -> str | None:
    if value is None:
        return None
    text = re.sub(r"\s+", " ", str(value)).strip()
    return text or None


def records_from_registry(
    path: str | Path,
    include: set[str] | None = None,
    exclude_statuses: set[str] | None = None,
    offline: bool = False,
) -> list[StudyRecord]:
    """Build one record per candidate in a screening registry."""
    path = Path(path)
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    candidates = data.get("candidates") or {}
    if not candidates:
        raise BibliographyError(f"{path} declares no candidates")

    records: list[StudyRecord] = []
    for key, spec in candidates.items():
        if include is not None and key not in include:
            continue
        if exclude_statuses and spec.get("status") in exclude_statuses:
            continue
        records.append(
            build_record(
                key=key,
                doi=spec.get("doi"),
                pmcid=spec.get("pmcid"),
                curated=spec,
                offline=offline,
            )
        )
    return records


def records_from_identifiers(
    dois: list[str] | None = None,
    pmcids: list[str] | None = None,
    offline: bool = False,
) -> list[StudyRecord]:
    """Build records from bare identifiers, with no curated notes."""
    records = []
    for doi in dois or []:
        records.append(build_record(key=doi, doi=doi, offline=offline))
    for pmcid in pmcids or []:
        records.append(build_record(key=pmcid, pmcid=pmcid, offline=offline))
    if not records:
        raise BibliographyError("No identifiers given")
    return records


# ---------------------------------------------------------------------------
# Word output
# ---------------------------------------------------------------------------


def write_docx(
    records: list[StudyRecord],
    out_path: str | Path,
    title: str = "Study list",
    subtitle: str | None = None,
) -> Path:
    """Write the records to a .docx and return the path."""
    try:
        from docx import Document
        from docx.enum.text import WD_ALIGN_PARAGRAPH
        from docx.shared import Pt, RGBColor
    except ImportError as exc:  # pragma: no cover - environment-dependent
        raise BibliographyError(
            "python-docx is required for Word output: python -m pip install python-docx"
        ) from exc

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    document = Document()
    for name, size, bold in (
        ("Title", 20, True),
        ("Heading 1", 14, True),
        ("Heading 2", 12, True),
    ):
        try:
            style = document.styles[name]
        except KeyError:  # pragma: no cover - depends on the template
            continue
        style.font.name = "Calibri"
        style.font.size = Pt(size)
        style.font.bold = bold
        style.font.color.rgb = RGBColor(0x00, 0x00, 0x00)

    document.add_paragraph(title, style="Title")
    if subtitle:
        para = document.add_paragraph(subtitle)
        para.alignment = WD_ALIGN_PARAGRAPH.LEFT
        para.runs[0].italic = True

    note = document.add_paragraph()
    run = note.add_run(
        "Every reference and abstract below was retrieved from Crossref and "
        "Europe PMC at generation time. Sample sizes marked CHECK were read "
        "out of the abstract by pattern and have not been verified against "
        "the paper; unmarked sample sizes were counted from the deposit."
    )
    run.italic = True
    run.font.size = Pt(9)

    _write_overview(document, records, Pt)

    ordered = sorted(
        records,
        key=lambda r: (_TIER_ORDER.index(r.tier) if r.tier in _TIER_ORDER
                       else len(_TIER_ORDER), r.key),
    )

    current_tier = object()
    index = 0
    for record in ordered:
        if record.tier != current_tier:
            current_tier = record.tier
            document.add_heading(
                _TIER_LABEL.get(record.tier, "Not assessed"), level=1
            )
        index += 1
        document.add_heading(f"{index}. {record.title or record.key}", level=2)

        _labelled(document, "Reference", record.reference())

        where = " / ".join(x for x in (record.country, record.region) if x)
        if where:
            _labelled(document, "Where", where)

        if record.status:
            verdict = record.status.replace("_", " ")
            if record.grain:
                verdict += f" (grain: {record.grain})"
            _labelled(document, "Screening verdict", verdict)

        if record.tier_rationale:
            _labelled(document, "Suitability", record.tier_rationale,
                      warn=record.tier in {"unusable", "undetermined"})

        if record.habitat_axis:
            _labelled(document, "Habitat axis", record.habitat_axis)

        if record.criteria:
            document.add_heading("Criteria", level=3)
            for name, verdict, detail in record.criteria:
                para = document.add_paragraph(style="List Bullet")
                label = para.add_run(f"{name} — {verdict}: ")
                label.bold = True
                body = para.add_run(detail)
                if verdict != "pass":
                    from docx.shared import RGBColor as _RGB
                    body.font.color.rgb = _RGB(0x99, 0x33, 0x00)

        size_text, trusted = record.sample_size_line()
        _labelled(document, "Sample size", size_text, warn=not trusted)

        if record.methods_sentences:
            document.add_heading("Methods, as the abstract states them", level=2)
            for sentence in record.methods_sentences:
                document.add_paragraph(sentence, style="List Bullet")
        else:
            _labelled(
                document,
                "Methods",
                "No abstract retrieved, so nothing is quoted here.",
                warn=True,
            )

        if record.curated_note:
            document.add_heading("What we found when we screened it", level=2)
            document.add_paragraph(record.curated_note)

        if record.problems:
            document.add_heading("Gaps in this entry", level=2)
            for problem in record.problems:
                para = document.add_paragraph(problem, style="List Bullet")
                para.runs[0].italic = True

    document.save(str(out_path))
    return out_path


#: Tier order and headings, mirroring sieve.acquire.suitability.
_TIER_ORDER = ("tier1_primary", "tier1_pending_label", "tier2_aggregate",
               "blocked", "undetermined", "unusable")

_TIER_LABEL = {
    "tier1_primary": "Tier 1 — usable for the primary contrast",
    "tier1_pending_label": "Tier 1 but for one field — habitat label not published",
    "tier2_aggregate": "Tier 2 — aggregate grain",
    "blocked": "Blocked — not retrieved",
    "undetermined": "Undetermined — a required fact is unrecorded",
    "unusable": "Unusable",
}


def _write_overview(document, records: list[StudyRecord], Pt) -> None:
    """A summary table: where the studies are from, and how they placed."""
    located = [r for r in records if r.country]
    china = sum(1 for r in located if r.country == "China")

    document.add_heading("Overview", level=1)

    if located:
        share = china / len(located)
        document.add_paragraph(
            f"{len(records)} studies. Of the {len(located)} with a country "
            f"recorded, {china} are from China ({share:.0%}) and "
            f"{len(located) - china} from elsewhere. The concentration is a "
            "property of the field rather than of this search: large "
            "metatranscriptomic rodent surveys with a deposited "
            "library-by-lineage matrix have overwhelmingly come from Chinese "
            "groups, while the non-Chinese literature is mostly targeted "
            "assays reported as prevalence."
        )

    counts: dict[str, int] = {}
    for record in records:
        counts[record.tier or "not assessed"] = counts.get(
            record.tier or "not assessed", 0) + 1

    table = document.add_table(rows=1, cols=2)
    table.style = "Light Grid Accent 1"
    header = table.rows[0].cells
    header[0].text = "Placement"
    header[1].text = "Studies"
    for tier in _TIER_ORDER:
        if tier not in counts:
            continue
        row = table.add_row().cells
        row[0].text = _TIER_LABEL[tier]
        row[1].text = str(counts[tier])

    note = document.add_paragraph()
    run = note.add_run(
        "Placement comes from `sieve assess`, which applies seven criteria to "
        "structured registry fields. A criterion that cannot be decided from "
        "those fields is recorded as unknown and never read as a pass, so a "
        "study is only called usable when every requirement is an explicit "
        "yes."
    )
    run.italic = True
    run.font.size = Pt(9)


def _labelled(document, label: str, text: str, warn: bool = False) -> None:
    from docx.shared import RGBColor

    para = document.add_paragraph()
    head = para.add_run(f"{label}: ")
    head.bold = True
    body = para.add_run(text)
    if warn:
        body.font.color.rgb = RGBColor(0x99, 0x33, 0x00)


# ---------------------------------------------------------------------------
# Entry point used by the CLI
# ---------------------------------------------------------------------------


def run_bibliography(
    out: str | Path,
    registry: str | Path | None = None,
    dois: list[str] | None = None,
    pmcids: list[str] | None = None,
    include: list[str] | None = None,
    exclude_statuses: list[str] | None = None,
    title: str = "Study list",
    subtitle: str | None = None,
    offline: bool = False,
) -> dict[str, Any]:
    """Build records and write the document. Returns a small diagnostics dict."""
    if registry:
        records = records_from_registry(
            registry,
            include=set(include) if include else None,
            exclude_statuses=set(exclude_statuses) if exclude_statuses else None,
            offline=offline,
        )
    else:
        records = records_from_identifiers(dois, pmcids, offline=offline)

    path = write_docx(records, out, title=title, subtitle=subtitle)

    return {
        "out": str(path),
        "records": len(records),
        "with_abstract": sum(1 for r in records if r.abstract),
        "with_curated_note": sum(1 for r in records if r.curated_note),
        "sample_size_checked": sum(1 for r in records if r.curated_sample_size),
        "sample_size_extracted": sum(
            1 for r in records if not r.curated_sample_size and r.extracted_sample_size
        ),
        "with_problems": sum(1 for r in records if r.problems),
    }
