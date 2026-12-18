"""Tests for the suitability scan.

The scan's value is entirely in its pessimism: it must never promote a
candidate on a fact nobody established. Most of what follows checks that an
unknown stays an unknown, and that each way of failing produces the right
tier rather than a generic rejection.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from sieve.acquire.suitability import (
    LINEAGE_TYPES,
    MIN_LINEAGES_FOR_LINEAGE_MODEL,
    SuitabilityError,
    assess_candidate,
    assess_registry,
    check_depth,
    check_grain,
    check_habitat_arms,
    check_host_overlap,
    check_lineage_breadth,
    check_response_shape,
    geography,
    report_markdown,
    run_assess,
)


def _spec(**assessment):
    """A candidate that passes everything, overridden by keyword."""
    base = dict(
        country="Testland",
        region="Nowhere",
        unit="library",
        response="three_state",
        habitat_arms=["settlement", "greenspace"],
        host_overlap_species=3,
        depth_source="published_column",
        lineages=40,
        lineage_type="viral",
    )
    base.update(assessment)
    return {"status": "verified_suitable", "title": "T", "assessment": base}


# ---------------------------------------------------------------------------
# Individual criteria
# ---------------------------------------------------------------------------


def test_a_complete_candidate_reaches_tier_one():
    assert assess_candidate("k", _spec()).tier == "tier1_primary"


@pytest.mark.parametrize(
    "check,field",
    [
        (check_response_shape, "response"),
        (check_grain, "unit"),
        (check_habitat_arms, "habitat_arms"),
        (check_depth, "depth_source"),
        (check_lineage_breadth, "lineages"),
    ],
)
def test_an_absent_field_is_unknown_and_names_itself(check, field):
    spec = _spec()
    del spec["assessment"][field]
    result = check(spec)
    assert result.verdict == "unknown"
    assert result.missing_field == field
    assert field in result.detail


def test_positives_only_fails_the_response_criterion():
    result = check_response_shape(_spec(response="positives_only"))
    assert result.verdict == "fail"
    assert "absence is unrecorded" in result.detail


def test_a_denominator_passes_the_response_criterion():
    assert check_response_shape(_spec(response="denominator")).verdict == "pass"


def test_an_unrecognised_response_shape_is_unknown_not_a_pass():
    result = check_response_shape(_spec(response="probably_fine"))
    assert result.verdict == "unknown"


def test_aggregate_grain_fails_the_grain_criterion():
    result = check_grain(_spec(unit="habitat_stratum"))
    assert result.verdict == "fail"
    assert "cannot be stacked" in result.detail


def test_grain_falls_back_to_the_top_level_field():
    """`grain:` predates `assessment.unit:` and must keep working."""
    spec = _spec()
    del spec["assessment"]["unit"]
    spec["grain"] = "library"
    assert check_grain(spec).verdict == "pass"


def test_one_arm_fails_and_says_which_one():
    result = check_habitat_arms(_spec(habitat_arms=["settlement"]))
    assert result.verdict == "fail"
    assert "settlement" in result.detail


def test_no_arms_at_all_fails_distinctly():
    result = check_habitat_arms(_spec(habitat_arms=[]))
    assert result.verdict == "fail"
    assert "No habitat label" in result.detail


def test_unknown_does_not_count_as_an_arm():
    result = check_habitat_arms(_spec(habitat_arms=["settlement", "unknown"]))
    assert result.verdict == "fail"


def test_host_overlap_is_moot_without_two_arms():
    spec = _spec(habitat_arms=["settlement"])
    del spec["assessment"]["host_overlap_species"]
    result = check_host_overlap(spec)
    assert result.verdict == "fail"
    assert "Moot" in result.detail


def test_zero_shared_species_fails_the_overlap_gate():
    result = check_host_overlap(_spec(host_overlap_species=0))
    assert result.verdict == "fail"
    assert "confound" in result.detail


def test_absent_depth_fails_and_explains_the_consequence():
    result = check_depth(_spec(depth_source="none"))
    assert result.verdict == "fail"
    assert "drops every row" in result.detail


def test_depth_is_not_required_at_aggregate_grain():
    result = check_depth(_spec(depth_source="not_applicable"))
    assert result.verdict == "pass"
    assert result.blocking_for_tier1 is False


def test_too_few_lineages_fails_but_does_not_block_tier_one():
    result = check_lineage_breadth(
        _spec(lineages=MIN_LINEAGES_FOR_LINEAGE_MODEL - 1)
    )
    assert result.verdict == "fail"
    assert result.blocking_for_tier1 is False


# ---------------------------------------------------------------------------
# Placement
# ---------------------------------------------------------------------------


def test_positives_only_is_unusable_whatever_else_is_right():
    """The red fox case: a perfect design with an unrecoverable response."""
    verdict = assess_candidate("redfox", _spec(response="positives_only"))
    assert verdict.tier == "unusable"
    assert "Response" in verdict.rationale


def test_aggregate_grain_with_a_real_response_is_tier_two():
    verdict = assess_candidate(
        "k", _spec(unit="habitat_stratum", response="denominator",
                   depth_source="not_applicable")
    )
    assert verdict.tier == "tier2_aggregate"


def test_a_missing_habitat_label_is_unusable_by_default():
    """Without declared evidence, an absent label is just an absent label."""
    verdict = assess_candidate("k", _spec(habitat_arms=[]))
    assert verdict.tier == "unusable"


def test_a_recoverable_habitat_label_gets_its_own_tier():
    """The Xin case: everything right except a label that exists upstream."""
    verdict = assess_candidate(
        "xin",
        _spec(habitat_arms=[], habitat_recoverable=True,
              habitat_recoverable_evidence="The authors analysed habitat."),
    )
    assert verdict.tier == "tier1_pending_label"
    assert "The authors analysed habitat." in verdict.rationale


def test_the_recoverable_tier_reports_missing_evidence_rather_than_implying_it():
    verdict = assess_candidate("k", _spec(habitat_arms=[], habitat_recoverable=True))
    assert "no evidence recorded" in verdict.rationale


def test_a_blocked_candidate_is_blocked_not_unusable():
    spec = _spec(unit="habitat_stratum", response="denominator",
                 depth_source="not_applicable")
    spec["status"] = "blocked"
    assert assess_candidate("k", spec).tier == "blocked"


def test_an_unknown_never_becomes_a_pass():
    spec = _spec()
    del spec["assessment"]["depth_source"]
    verdict = assess_candidate("k", spec)
    assert verdict.tier == "undetermined"
    assert "never read as a pass" in verdict.rationale
    assert "depth_source" in verdict.missing_fields()


def test_undetermined_lists_every_unresolved_criterion():
    spec = _spec()
    del spec["assessment"]["depth_source"]
    del spec["assessment"]["unit"]
    verdict = assess_candidate("k", spec)
    assert len(verdict.missing_fields()) == 2


# ---------------------------------------------------------------------------
# Geography and reporting
# ---------------------------------------------------------------------------


def test_geography_counts_china_against_the_rest():
    items = [
        assess_candidate("a", _spec(country="China")),
        assess_candidate("b", _spec(country="China")),
        assess_candidate("c", _spec(country="Finland")),
    ]
    geo = geography(items)
    assert geo["china"] == 2
    assert geo["non_china"] == 1
    assert geo["china_share"] == pytest.approx(2 / 3)


def test_geography_reports_candidates_with_no_country():
    spec = _spec()
    del spec["assessment"]["country"]
    geo = geography([assess_candidate("a", spec)])
    assert geo["country_unrecorded"] == 1
    assert geo["china_share"] is None


def test_the_report_names_the_fields_that_would_settle_an_unknown():
    spec = _spec()
    del spec["assessment"]["depth_source"]
    text = report_markdown([assess_candidate("k", spec)])
    assert "What the registry does not yet record" in text
    assert "`depth_source`" in text


def test_the_report_groups_by_tier():
    items = [
        assess_candidate("good", _spec()),
        assess_candidate("bad", _spec(response="positives_only")),
    ]
    text = report_markdown(items)
    assert text.index("Tier 1") < text.index("Unusable")


# ---------------------------------------------------------------------------
# Registry input
# ---------------------------------------------------------------------------


def test_an_empty_registry_is_refused(tmp_path):
    path = tmp_path / "empty.yaml"
    path.write_text("schema_version: 1\n", encoding="utf-8")
    with pytest.raises(SuitabilityError, match="no candidates"):
        assess_registry(path)


def test_a_candidate_with_no_assessment_block_is_undetermined(tmp_path):
    path = tmp_path / "r.yaml"
    path.write_text(
        yaml.safe_dump(
            {"candidates": {"bare": {"status": "reachable", "title": "T"}}}
        ),
        encoding="utf-8",
    )
    verdict = assess_registry(path)[0]
    assert verdict.tier == "undetermined"
    assert verdict.missing_fields()


def test_run_assess_writes_the_report(tmp_path):
    registry = tmp_path / "r.yaml"
    registry.write_text(
        yaml.safe_dump({"candidates": {"good": _spec()}}), encoding="utf-8"
    )
    out = tmp_path / "nested" / "scan.md"
    report = run_assess(registry, out=out)
    assert out.exists()
    assert report["tiers"] == {"tier1_primary": 1}


# ---------------------------------------------------------------------------
# The real registry
# ---------------------------------------------------------------------------


def test_the_projects_own_registry_assesses_cleanly():
    """Every candidate must carry enough fields to be placed."""
    results = assess_registry("config/screening_candidates.yaml")
    assert results
    undetermined = [r.key for r in results if r.tier == "undetermined"]
    assert not undetermined, (
        f"these candidates cannot be placed: {undetermined}. Fill their "
        "`assessment:` fields rather than loosening the scan."
    )


def test_the_registry_has_non_chinese_candidates():
    """A survey that only finds Chinese studies has not been run properly."""
    results = assess_registry("config/screening_candidates.yaml")
    located = [r for r in results if r.country]
    non_china = [r for r in located if r.country != "China"]
    assert len(non_china) >= 5, (
        "fewer than five non-Chinese candidates; the geographic survey has "
        "regressed"
    )


def test_too_few_lineages_cannot_reach_tier1():
    """Tier 1 means "enters the library-level likelihood", and that likelihood
    is over viral lineages. A source that assays none of them is not a tier-1
    dataset however good its design, so a definite lineage-breadth failure
    must block even when every other criterion passes.

    The case this guards against is real: kenya_laikipia_landuse screens 884
    individual animals against a fixed eight-genus panel with explicit
    denominators, across paired agricultural and wild sites, with 12 host
    species sampled in more than one habitat. Every structural criterion
    passes. Not one of the eight genera is a virus.
    """
    spec = {
        "status": "verified_suitable",
        "title": "Structurally perfect, no viral lineages",
        "assessment": {
            "country": "Kenya", "region": "Africa",
            "unit": "animal", "response": "denominator",
            "habitat_arms": ["agricultural", "wild"],
            "host_overlap_species": 12,
            "depth_source": "not_applicable",
            "lineages": 0,
            "evidence": "x",
        },
    }
    assessed = assess_candidate("probe", spec)
    assert assessed.tier != "tier1_primary", assessed.rationale
    assert assessed.tier == "unusable"
    assert "lineage breadth" in assessed.rationale


def test_a_tier1_rationale_does_not_claim_more_than_was_checked():
    """"Every criterion passes explicitly" must not be said over an unknown."""
    spec = {
        "status": "verified_suitable",
        "title": "Blocking criteria pass, lineage count unrecorded",
        "assessment": {
            "country": "China", "region": "East Asia",
            "unit": "library", "response": "three_state",
            "habitat_arms": ["settlement", "greenspace"],
            "host_overlap_species": 2,
            "depth_source": "published_column",
            "evidence": "x",
        },
    }
    assessed = assess_candidate("probe", spec)
    assert assessed.tier == "tier1_primary"
    assert "explicitly" not in assessed.rationale
    assert "lineage breadth" in assessed.rationale


# ---------------------------------------------------------------------------
# What the panel assayed, not just how much of it
# ---------------------------------------------------------------------------


def test_a_non_viral_panel_fails_however_many_taxa_it_assayed():
    """Eight bacterial genera are not eight lineages.

    Sieve's likelihood is over mammal-associated viral families. A panel that
    assays none of them contributes no cell, so the count is irrelevant and
    must not be allowed to clear the breadth threshold on its own.
    """
    result = check_lineage_breadth(
        _spec(lineages=40, lineage_type="non_viral", assayed_taxa=40)
    )
    assert result.verdict == "fail"
    assert "no viruses" in result.detail


def test_an_empty_panel_fails_with_its_own_reason():
    result = check_lineage_breadth(_spec(lineages=0, lineage_type="none"))
    assert result.verdict == "fail"
    assert "assayed at all" in result.detail


def test_a_mixed_panel_counts_only_its_viral_lineages():
    """Xin et al.: 77 assayed taxa, of which 42 are viral."""
    result = check_lineage_breadth(
        _spec(lineages=42, lineage_type="mixed", assayed_taxa=77)
    )
    assert result.verdict == "pass"
    assert "42 viral lineages" in result.detail
    assert "77 taxa assayed" in result.detail


def test_a_count_without_a_type_is_unknown_not_a_pass():
    """The ambiguity the field exists to remove: 8 lineages of what?"""
    spec = _spec(lineages=40)
    del spec["assessment"]["lineage_type"]
    result = check_lineage_breadth(spec)
    assert result.verdict == "unknown"
    assert result.missing_field == "lineage_type"


def test_an_unrecognised_lineage_type_is_not_read_as_viral():
    result = check_lineage_breadth(_spec(lineages=40, lineage_type="virus-ish"))
    assert result.verdict == "unknown"
    assert result.missing_field == "lineage_type"


def test_a_non_viral_panel_cannot_reach_tier1_even_when_all_else_passes():
    """kenya_laikipia_landuse: 884 animals, explicit denominators, paired
    habitat arms, 12 host species across arms — and no viruses."""
    assessed = assess_candidate(
        "kenya", _spec(lineages=0, lineage_type="non_viral", assayed_taxa=8)
    )
    assert assessed.tier == "unusable"
    assert "lineage breadth" in assessed.rationale


def test_every_registry_entry_declares_what_its_panel_assayed():
    """`lineages` without `lineage_type` is the defect this field closes, so
    no entry may carry one without the other."""
    registry = yaml.safe_load(
        Path("config/screening_candidates.yaml").read_text(encoding="utf-8")
    )
    missing = []
    for key, spec in (registry["candidates"] or {}).items():
        assessment = spec.get("assessment") or {}
        if "lineage_type" not in assessment:
            missing.append(key)
            continue
        if assessment["lineage_type"] not in LINEAGE_TYPES:
            missing.append(f"{key} (bad value {assessment['lineage_type']!r})")
        # A mixed or non-viral panel must say how big it really was, or the
        # gap between assayed and modellable disappears into `lineages`.
        # Only where the deposit was actually opened: an entry read from an
        # abstract cannot be asked for a panel size nobody has counted, and
        # demanding one would invite a guess.
        retrieved = spec.get("status") in {
            "verified_suitable", "verified_unsuitable", "suitable_after_repair",
        }
        if retrieved and assessment["lineage_type"] in {"mixed", "non_viral"} \
                and not assessment.get("assayed_taxa"):
            missing.append(f"{key} (no assayed_taxa)")
    assert not missing, f"entries with an unusable lineage_type: {missing}"
