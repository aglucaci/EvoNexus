"""Assess each registered candidate against this project's actual requirements.

`sieve screen` answers one question about one file: does this table carry a
three-state response? That is necessary and nowhere near sufficient. A
dataset also has to be at the right grain, carry two habitat arms, share host
species between them, publish a depth denominator, and cover enough viral
lineages for a lineage-level model. A source can pass the screener and still
be useless, and the Guangdong deposit is the standing proof: a clean matrix
of 185,416 cells, every one of which drops for want of a habitat label.

This module makes those requirements explicit, one criterion at a time, and
applies them to every candidate in the registry.

**It reads structured fields, never prose.** Each candidate may carry an
``assessment:`` block giving the unit of analysis, the shape of the response,
the habitat arms, the host overlap, where depth comes from, how many lineages
there are, and the country. Those are facts someone established by reading
the paper or measuring the deposit. A criterion that cannot be decided from
them returns ``unknown`` and names the field that would settle it — it does
not guess from the note, because a note is written for a human reader and
reads as confident whether or not the underlying fact was checked.

**An unknown is not a pass.** The verdict is deliberately pessimistic:
nothing reaches `tier1_primary` unless every tier-1 criterion is an explicit
pass. This is the same discipline as the three-state response — an unmeasured
thing is recorded as unmeasured, never defaulted to the convenient value.

The tiers:

``tier1_primary``
    Library grain, three-state response, two habitat arms, host overlap and
    a depth denominator. Can enter the library-level likelihood.
``tier1_pending_label``
    Right grain and right response, but the habitat label is not published.
    Reserved for sources where the registry records, with evidence, that
    the label exists upstream — one email away, not one reanalysis away.
``tier2_aggregate``
    A real response over a stated denominator, but at a coarser grain —
    a study, a country, a habitat stratum. Informs lineage-level parameters;
    cannot be stacked beside tier-1 rows.
``blocked``
    Would plausibly qualify, but the artifact has not been retrieved.
``unusable``
    Fails a criterion that no amount of further work fixes, such as a
    positives-only table or an absent habitat label.
``undetermined``
    Too many unknowns to place. The report says which field to fill.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

#: Response shapes a source can have, ordered from most to least useful.
RESPONSE_SHAPES = (
    "three_state",     # positive / negative / unassessable, per cell
    "denominator",     # k positive of n tested, per stratum
    "positives_only",  # a row exists because something was found
    "none",            # no detection data at all
)

#: Units of analysis a source can be keyed on.
UNITS = ("library", "animal", "habitat_stratum", "study", "none")

#: Units fine enough for the library-level likelihood.
_TIER1_UNITS = {"library", "animal"}

#: How many distinct viral lineages a source needs before a lineage-level
#: contrast means anything. One lineage gives a prevalence comparison, not a
#: hierarchical model over lineages.
MIN_LINEAGES_FOR_LINEAGE_MODEL = 5

#: What a source's assayed panel consists of. `lineages` counts the eligible
#: VIRAL lineages; this says what was assayed to produce that count, which a
#: bare number cannot. `mixed` means viruses were assayed alongside bacteria
#: or parasites and `lineages` counts only the viral ones — record the full
#: panel size in `assayed_taxa` so the difference stays visible.
LINEAGE_TYPES = ("viral", "mixed", "non_viral", "none")

#: Panels that cannot contribute to a likelihood over viral lineages, whatever
#: their size.
_NON_VIRAL_PANELS = {"non_viral", "none"}

#: How many host species must appear in both arms to pass the overlap gate.
MIN_SHARED_HOST_SPECIES = 1


@dataclass
class CriterionResult:
    """One requirement, applied to one candidate."""

    name: str
    verdict: str                 # "pass" | "fail" | "unknown"
    detail: str
    blocking_for_tier1: bool = True
    missing_field: str | None = None

    def symbol(self) -> str:
        return {"pass": "yes", "fail": "no", "unknown": "?"}[self.verdict]


@dataclass
class Assessment:
    """Every criterion applied to one candidate, plus the overall placement."""

    key: str
    title: str | None
    status: str | None
    country: str | None
    region: str | None
    criteria: list[CriterionResult] = field(default_factory=list)
    tier: str = "undetermined"
    rationale: str = ""

    def failures(self) -> list[CriterionResult]:
        return [c for c in self.criteria if c.verdict == "fail"]

    def unknowns(self) -> list[CriterionResult]:
        return [c for c in self.criteria if c.verdict == "unknown"]

    def missing_fields(self) -> list[str]:
        return sorted({c.missing_field for c in self.unknowns() if c.missing_field})


class SuitabilityError(ValueError):
    """Raised when the registry cannot be assessed at all."""


# ---------------------------------------------------------------------------
# Individual criteria
# ---------------------------------------------------------------------------


def _unknown(name: str, field_name: str, why: str, blocking: bool = True
             ) -> CriterionResult:
    return CriterionResult(
        name=name,
        verdict="unknown",
        detail=f"{why} Fill `assessment.{field_name}` to settle it.",
        blocking_for_tier1=blocking,
        missing_field=field_name,
    )


def check_response_shape(spec: dict[str, Any]) -> CriterionResult:
    """Does the source distinguish detected from tested-and-absent?"""
    shape = (spec.get("assessment") or {}).get("response")
    if shape is None:
        return _unknown(
            "three-state response", "response",
            "The shape of the response is not recorded.",
        )
    if shape not in RESPONSE_SHAPES:
        return CriterionResult(
            "three-state response", "unknown",
            f"`{shape}` is not one of {list(RESPONSE_SHAPES)}.",
            missing_field="response",
        )
    if shape == "three_state":
        return CriterionResult(
            "three-state response", "pass",
            "Positive, negative and unassessable are distinguished per cell.",
        )
    if shape == "denominator":
        return CriterionResult(
            "three-state response", "pass",
            "Negatives are arithmetic: k positive of n tested.",
        )
    if shape == "positives_only":
        return CriterionResult(
            "three-state response", "fail",
            "A row exists because something was found, so absence is "
            "unrecorded and cannot be recovered.",
        )
    return CriterionResult(
        "three-state response", "fail", "No detection data at all."
    )


def check_grain(spec: dict[str, Any]) -> CriterionResult:
    """Is the unit of analysis fine enough for the library-level likelihood?"""
    unit = (spec.get("assessment") or {}).get("unit") or spec.get("grain")
    if unit is None:
        return _unknown("library grain", "unit",
                        "The unit of analysis is not recorded.")
    if unit not in UNITS:
        return CriterionResult("library grain", "unknown",
                               f"`{unit}` is not one of {list(UNITS)}.",
                               missing_field="unit")
    if unit in _TIER1_UNITS:
        return CriterionResult("library grain", "pass",
                               f"A row is one {unit}.")
    return CriterionResult(
        "library grain", "fail",
        f"A row is one {unit.replace('_', ' ')}, which cannot be stacked "
        "beside library rows in one likelihood.",
    )


def check_habitat_arms(spec: dict[str, Any]) -> CriterionResult:
    """Are there at least two habitat categories to contrast?"""
    arms = (spec.get("assessment") or {}).get("habitat_arms")
    if arms is None:
        return _unknown("two habitat arms", "habitat_arms",
                        "The habitat arms are not recorded.")
    arms = [str(a).strip() for a in arms if str(a).strip()]
    usable = [a for a in arms if a != "unknown"]
    if len(usable) >= 2:
        return CriterionResult("two habitat arms", "pass",
                               f"Arms: {', '.join(usable)}.")
    if not usable:
        return CriterionResult(
            "two habitat arms", "fail",
            "No habitat label is published at any level.",
        )
    return CriterionResult(
        "two habitat arms", "fail",
        f"Only one arm ({usable[0]}); there is nothing to contrast it with.",
    )


def check_host_overlap(spec: dict[str, Any]) -> CriterionResult:
    """Does any host species appear in both arms? This is QC gate G5."""
    assessment = spec.get("assessment") or {}
    shared = assessment.get("host_overlap_species")
    if shared is None:
        arms = assessment.get("habitat_arms")
        if arms is None:
            # The arms are unrecorded, not absent. "There is nothing to
            # overlap" would be a conclusion drawn from our own ignorance,
            # which is the one inference this module exists to refuse.
            return _unknown(
                "host overlap (G5)", "habitat_arms",
                "Neither the overlap count nor the habitat arms are recorded.",
            )
        usable = [a for a in arms if str(a).strip() != "unknown"]
        if len(usable) < 2:
            return CriterionResult(
                "host overlap (G5)", "fail",
                "Moot: there are not two arms for a species to appear in.",
            )
        return _unknown("host overlap (G5)", "host_overlap_species",
                        "The number of species in both arms is not recorded.")
    shared = int(shared)
    if shared >= MIN_SHARED_HOST_SPECIES:
        return CriterionResult(
            "host overlap (G5)", "pass",
            f"{shared} host species appear in both arms.",
        )
    return CriterionResult(
        "host overlap (G5)", "fail",
        "No host species appears in both arms, so every comparison would "
        "confound habitat with species.",
    )


def check_depth(spec: dict[str, Any]) -> CriterionResult:
    """Is a per-library depth denominator available?"""
    source = (spec.get("assessment") or {}).get("depth_source")
    if source is None:
        return _unknown("depth denominator", "depth_source",
                        "Where depth comes from is not recorded.")
    source = str(source).strip().lower()
    if source in {"none", "unavailable", ""}:
        return CriterionResult(
            "depth denominator", "fail",
            "No per-library depth is published or recoverable. The analysis "
            "frame drops every row whose effective_depth is missing.",
        )
    labels = {
        "published_column": "a depth column in the deposit",
        "sra_runinfo": "SRA RunInfo, joined on library name",
        "gsa_runinfo": "GSA RunInfo, joined on library name",
        "not_applicable": "not applicable at this grain",
    }
    if source == "not_applicable":
        return CriterionResult(
            "depth denominator", "pass",
            "Not applicable: an aggregate denominator needs no read depth.",
            blocking_for_tier1=False,
        )
    return CriterionResult("depth denominator", "pass",
                           f"Depth comes from {labels.get(source, source)}.")


def check_lineage_breadth(spec: dict[str, Any]) -> CriterionResult:
    """Are there enough viral lineages for a lineage-level model?

    Two separate questions, and the second is easy to miss. `lineages` counts
    the ELIGIBLE VIRAL lineages, not the assayed taxa, and `lineage_type` says
    what the panel assayed. A bare count cannot distinguish a virome study
    from a bacterial PCR panel, so without the type a study screening 884
    animals against eight genera of bacteria and apicomplexa reads as eight
    lineages and sails through. Sieve's likelihood is over mammal-associated
    viral families (config/viral_filters.yaml); nothing else can enter it.
    """
    assessment = spec.get("assessment") or {}
    kind = assessment.get("lineage_type")
    lineages = assessment.get("lineages")

    if kind is not None and kind not in LINEAGE_TYPES:
        return CriterionResult("lineage breadth", "unknown",
                               f"`{kind}` is not one of {list(LINEAGE_TYPES)}.",
                               blocking_for_tier1=False,
                               missing_field="lineage_type")
    if kind in _NON_VIRAL_PANELS:
        detail = {
            "non_viral": "The assayed panel contains no viruses, so no cell "
                         "can enter a likelihood defined over viral lineages.",
            "none": "No lineages are assayed at all.",
        }[kind]
        return CriterionResult("lineage breadth", "fail", detail,
                               blocking_for_tier1=False)

    if lineages is None:
        return _unknown("lineage breadth", "lineages",
                        "The number of viral lineages is not recorded.",
                        blocking=False)

    lineages = int(lineages)
    if lineages < MIN_LINEAGES_FOR_LINEAGE_MODEL:
        # Decided by the count alone: too few is too few whatever they are,
        # so this needs no type and reports the same way it always has.
        return CriterionResult(
            "lineage breadth", "fail",
            f"Only {lineages} lineage(s). That supports a prevalence "
            "comparison, not a hierarchical model over lineages.",
            blocking_for_tier1=False,
        )
    if kind is None:
        # The type only decides anything once the count would otherwise pass,
        # and that is exactly where the ambiguity bites: 40 lineages of what?
        return _unknown(
            "lineage breadth", "lineage_type",
            f"{lineages} lineage(s) recorded, but not whether the panel is "
            "viral. A count alone cannot tell a virome from a PCR panel.",
            blocking=False)

    assayed = assessment.get("assayed_taxa")
    suffix = (f" ({assayed} taxa assayed, of which {lineages} viral)"
              if kind == "mixed" and assayed else "")
    # Non-blocking throughout: this criterion does not by itself decide a
    # tier. Placement refuses tier 1 over a definite failure here; see
    # `_place`.
    return CriterionResult("lineage breadth", "pass",
                           f"{lineages} viral lineages{suffix}.",
                           blocking_for_tier1=False)


def check_retrieved(spec: dict[str, Any]) -> CriterionResult:
    """Has the artifact actually been obtained and screened?"""
    status = spec.get("status")
    if status in {"verified_suitable", "verified_unsuitable", "suitable_after_repair"}:
        return CriterionResult("retrieved", "pass",
                               f"Status `{status}`: retrieved and screened.")
    if status == "blocked":
        return CriterionResult(
            "retrieved", "fail",
            "The host refuses automated retrieval. Save the tables by hand "
            "and run `sieve screen` on them.",
        )
    if status == "no_artifact":
        return CriterionResult("retrieved", "fail",
                               "No processed table is published; reads only.")
    if status == "literature_only":
        return CriterionResult("retrieved", "fail",
                               "Relevant study, but nothing to screen.")
    if status == "reachable":
        return CriterionResult("retrieved", "unknown",
                               "An artifact URL resolves, but it has not been "
                               "screened yet. Run `sieve scan`.")
    return CriterionResult("retrieved", "unknown",
                           f"Unrecognised status `{status}`.")


#: Every criterion, in the order they appear in the report.
CRITERIA = (
    check_retrieved,
    check_response_shape,
    check_grain,
    check_habitat_arms,
    check_host_overlap,
    check_depth,
    check_lineage_breadth,
)


# ---------------------------------------------------------------------------
# Placement
# ---------------------------------------------------------------------------


def _place(results: list[CriterionResult], spec: dict[str, Any]) -> tuple[str, str]:
    """Decide a tier from the criteria. Pessimistic by construction."""
    by_name = {c.name: c for c in results}
    response = by_name["three-state response"]
    grain = by_name["library grain"]
    retrieved = by_name["retrieved"]

    if response.verdict == "fail":
        return "unusable", f"Response: {response.detail}"

    habitat = by_name["two habitat arms"]
    if habitat.verdict == "fail" and grain.verdict == "pass":
        # A dataset whose only defect is an unpublished habitat label is not
        # in the same position as one whose zeros do not exist. The label
        # either exists upstream or it does not, and that is a fact about the
        # study rather than a reading of the table — so it has to be declared
        # in the registry, with the evidence, before this branch applies.
        recoverable = (spec.get("assessment") or {}).get("habitat_recoverable")
        if recoverable:
            return (
                "tier1_pending_label",
                "Everything else passes. The habitat label is not published "
                "but is recorded as existing upstream: "
                f"{(spec.get('assessment') or {}).get('habitat_recoverable_evidence') or 'no evidence recorded'}",
            )
        return "unusable", f"Habitat: {habitat.detail}"

    if retrieved.verdict == "fail" and spec.get("status") == "blocked":
        return "blocked", retrieved.detail

    blocking = [c for c in results if c.blocking_for_tier1]
    # A definite failure anywhere rules out tier 1, including on a criterion
    # that is not blocking on its own. `blocking_for_tier1` governs whether an
    # UNKNOWN holds a candidate back; it was never meant to let a known
    # failure through. Without this, a study whose every structural criterion
    # passes but which assays no eligible viral lineage at all was placed in
    # tier 1 — "enters the library-level likelihood" — under the rationale
    # "every tier-1 criterion passes explicitly". See kenya_laikipia_landuse:
    # 884 animals, explicit denominators, paired habitat arms, 12 host species
    # across arms, and eight assayed genera of which none is a virus.
    definite_failures = [c for c in results if c.verdict == "fail"]
    if not definite_failures and all(c.verdict == "pass" for c in blocking):
        # Non-blocking criteria can still be unresolved. Saying "every
        # criterion passes" over an unknown would overstate what was checked,
        # and this rationale is quoted in the report a reader uses to decide.
        open_questions = [c.name for c in results if c.verdict == "unknown"]
        if open_questions:
            return (
                "tier1_primary",
                "Every blocking tier-1 criterion passes; still unrecorded: "
                + ", ".join(open_questions) + ".",
            )
        return (
            "tier1_primary",
            "Every tier-1 criterion passes explicitly.",
        )

    if grain.verdict == "fail" and response.verdict == "pass":
        return (
            "tier2_aggregate",
            "A real response over a stated denominator, at a grain coarser "
            "than the library.",
        )

    # Same reasoning as the tier-1 guard above: a definite failure is a
    # finding whether or not the criterion blocks on an unknown.
    failed = definite_failures
    if failed:
        return "unusable", "; ".join(f"{c.name}: {c.detail}" for c in failed)

    unknown = [c.name for c in blocking if c.verdict == "unknown"]
    return (
        "undetermined",
        f"Unresolved: {', '.join(unknown)}. An unknown is never read as a pass.",
    )


def assess_candidate(key: str, spec: dict[str, Any]) -> Assessment:
    """Apply every criterion to one registry entry."""
    results = [check(spec) for check in CRITERIA]
    tier, rationale = _place(results, spec)
    assessment = spec.get("assessment") or {}
    title = spec.get("title")
    if title:
        title = re.sub(r"\s+", " ", str(title)).strip()
    return Assessment(
        key=key,
        title=title,
        status=spec.get("status"),
        country=assessment.get("country"),
        region=assessment.get("region"),
        criteria=results,
        tier=tier,
        rationale=rationale,
    )


def assess_registry(path: str | Path) -> list[Assessment]:
    """Apply every criterion to every candidate in a registry."""
    path = Path(path)
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    candidates = data.get("candidates") or {}
    if not candidates:
        raise SuitabilityError(f"{path} declares no candidates")
    return [assess_candidate(key, spec) for key, spec in candidates.items()]


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

_TIER_ORDER = ("tier1_primary", "tier1_pending_label", "tier2_aggregate",
               "blocked", "undetermined", "unusable")

_TIER_LABEL = {
    "tier1_primary": "Tier 1 — enters the library-level likelihood",
    "tier1_pending_label": "Tier 1 but for one field — right grain, right response, habitat label not published",
    "tier2_aggregate": "Tier 2 — aggregate grain, informs lineage parameters",
    "blocked": "Blocked — would plausibly qualify, not retrieved",
    "undetermined": "Undetermined — a required fact is unrecorded",
    "unusable": "Unusable — fails a criterion no further work fixes",
}


def geography(assessments: list[Assessment]) -> dict[str, Any]:
    """Where the evidence comes from, and how concentrated it is."""
    countries: dict[str, int] = {}
    regions: dict[str, int] = {}
    unrecorded = 0
    for item in assessments:
        if item.country:
            countries[item.country] = countries.get(item.country, 0) + 1
        else:
            unrecorded += 1
        if item.region:
            regions[item.region] = regions.get(item.region, 0) + 1

    total_located = sum(countries.values())
    china = countries.get("China", 0)
    return {
        "countries": dict(sorted(countries.items(), key=lambda kv: -kv[1])),
        "regions": dict(sorted(regions.items(), key=lambda kv: -kv[1])),
        "country_unrecorded": unrecorded,
        "located": total_located,
        "china": china,
        "non_china": total_located - china,
        "china_share": (china / total_located) if total_located else None,
    }


def report_markdown(assessments: list[Assessment]) -> str:
    """A written report: the table, then the tiers, then what is missing."""
    lines: list[str] = ["# Suitability scan", ""]

    geo = geography(assessments)
    lines.append(
        f"{len(assessments)} candidates assessed against "
        f"{len(CRITERIA)} criteria."
    )
    if geo["located"]:
        share = geo["china_share"]
        lines.append(
            f"Geography: {geo['china']} of {geo['located']} located candidates "
            f"are from China ({share:.0%}), {geo['non_china']} from elsewhere."
            + (f" {geo['country_unrecorded']} have no country recorded."
               if geo["country_unrecorded"] else "")
        )
        lines.append("")
        lines.append("| Country | Candidates |")
        lines.append("|---|---|")
        for country, count in geo["countries"].items():
            lines.append(f"| {country} | {count} |")
    lines.append("")

    criterion_names = [c.name for c in assessments[0].criteria] if assessments else []
    lines.append("| Candidate | Country | Tier | " + " | ".join(criterion_names) + " |")
    lines.append("|---" * (3 + len(criterion_names)) + "|")
    for item in sorted(assessments, key=lambda a: _TIER_ORDER.index(a.tier)):
        cells = " | ".join(c.symbol() for c in item.criteria)
        lines.append(
            f"| {item.key} | {item.country or '—'} | "
            f"{item.tier.replace('_', ' ')} | {cells} |"
        )
    lines.append("")

    for tier in _TIER_ORDER:
        members = [a for a in assessments if a.tier == tier]
        if not members:
            continue
        lines.append(f"## {_TIER_LABEL[tier]}")
        lines.append("")
        for item in members:
            lines.append(f"**{item.key}** — {item.title or 'untitled'}")
            lines.append("")
            lines.append(f"{item.rationale}")
            lines.append("")
            for criterion in item.criteria:
                if criterion.verdict != "pass":
                    lines.append(
                        f"- *{criterion.name}* ({criterion.verdict}): "
                        f"{criterion.detail}"
                    )
            lines.append("")

    gaps = {a.key: a.missing_fields() for a in assessments if a.missing_fields()}
    if gaps:
        lines.append("## What the registry does not yet record")
        lines.append("")
        lines.append(
            "Each line is a fact the scan could not establish. An unknown is "
            "never read as a pass, so filling these can only move a candidate "
            "up or confirm it down."
        )
        lines.append("")
        for key, fields in sorted(gaps.items()):
            lines.append(f"- `{key}`: {', '.join('`' + f + '`' for f in fields)}")
        lines.append("")

    return "\n".join(lines)


def run_assess(registry: str | Path, out: str | Path | None = None) -> dict[str, Any]:
    """Assess a registry, optionally writing the markdown report."""
    assessments = assess_registry(registry)
    text = report_markdown(assessments)
    if out:
        path = Path(out)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    tiers: dict[str, int] = {}
    for item in assessments:
        tiers[item.tier] = tiers.get(item.tier, 0) + 1
    return {
        "assessments": assessments,
        "markdown": text,
        "tiers": tiers,
        "geography": geography(assessments),
        "out": str(out) if out else None,
    }
