"""The A3 feasibility audit decides which analysis a run may report.

These tests pin the two properties that make it worth having: the Path A /
Path B verdict follows the configured counts rather than any selection
result, and a lineage seen only in pooled or unresolved libraries never
reports a host breadth it does not have.
"""

from __future__ import annotations

import pandas as pd
import pytest

from sieve.evolution.audit import (
    a3_verdict,
    audit_candidates,
    host_breadth_table,
    verdict_markdown,
)

CFG = {
    "a3_audit": {
        "min_eligible_lineages": 2,
        "min_hosts_per_lineage": 2,
        "min_host_metadata_complete": 0.0,
        "on_path_b": "withhold_selection",
    }
}


def _candidates(rows):
    return pd.DataFrame(rows)


def _gated(lineages, eligible):
    return pd.DataFrame(
        {"lineage": lineages, "selection_eligible": eligible}
    )


def test_path_a_when_enough_lineages_qualify():
    candidates = _candidates([
        {"lineage": "v1", "n_hosts": 3, "host_metadata_complete": 1.0},
        {"lineage": "v2", "n_hosts": 2, "host_metadata_complete": 1.0},
    ])
    verdict, _ = a3_verdict(candidates, _gated(["v1", "v2"], [True, True]), CFG)
    assert verdict["path"] == "A"
    assert verdict["run_selection"] is True
    assert verdict["counts"]["n_qualifying"] == 2
    assert verdict["qualifying_lineages"] == ["v1", "v2"]


def test_single_host_lineage_does_not_qualify():
    """A cross-host comparison is undefined for one host, however clean."""
    candidates = _candidates([
        {"lineage": "v1", "n_hosts": 1, "host_metadata_complete": 1.0},
        {"lineage": "v2", "n_hosts": 1, "host_metadata_complete": 1.0},
        {"lineage": "v3", "n_hosts": 1, "host_metadata_complete": 1.0},
    ])
    verdict, _ = a3_verdict(
        candidates, _gated(["v1", "v2", "v3"], [True, True, True]), CFG
    )
    assert verdict["path"] == "B"
    assert verdict["counts"]["n_selection_eligible"] == 3
    assert verdict["counts"]["n_qualifying"] == 0
    assert verdict["shortfalls"]["too_few_hosts"] == 3


def test_path_b_withholds_selection_by_default():
    candidates = _candidates([
        {"lineage": "v1", "n_hosts": 4, "host_metadata_complete": 1.0},
    ])
    verdict, _ = a3_verdict(candidates, _gated(["v1"], [True]), CFG)
    assert verdict["path"] == "B"
    assert verdict["run_selection"] is False


def test_path_b_can_be_configured_to_run_and_label():
    cfg = {"a3_audit": dict(CFG["a3_audit"], on_path_b="run_and_label_underpowered")}
    candidates = _candidates([
        {"lineage": "v1", "n_hosts": 4, "host_metadata_complete": 1.0},
    ])
    verdict, _ = a3_verdict(candidates, _gated(["v1"], [True]), cfg)
    assert verdict["path"] == "B"
    assert verdict["run_selection"] is True


def test_failing_the_eligibility_gate_blocks_qualification():
    candidates = _candidates([
        {"lineage": "v1", "n_hosts": 5, "host_metadata_complete": 1.0},
        {"lineage": "v2", "n_hosts": 5, "host_metadata_complete": 1.0},
    ])
    verdict, _ = a3_verdict(candidates, _gated(["v1", "v2"], [False, False]), CFG)
    assert verdict["path"] == "B"
    assert verdict["shortfalls"]["failed_selection_gate"] == 2


def test_metadata_completeness_threshold_applies():
    cfg = {"a3_audit": dict(CFG["a3_audit"], min_host_metadata_complete=0.9)}
    candidates = _candidates([
        {"lineage": "v1", "n_hosts": 3, "host_metadata_complete": 0.5},
        {"lineage": "v2", "n_hosts": 3, "host_metadata_complete": 1.0},
    ])
    verdict, _ = a3_verdict(candidates, _gated(["v1", "v2"], [True, True]), cfg)
    assert verdict["counts"]["n_qualifying"] == 1
    assert verdict["path"] == "B"


def test_empty_candidates_yield_path_b_not_a_crash():
    verdict, _ = a3_verdict(
        audit_candidates(pd.DataFrame(), {}), pd.DataFrame(), CFG
    )
    assert verdict["path"] == "B"
    assert verdict["counts"]["n_lineages_with_sequence"] == 0
    assert "Path B" in verdict_markdown(verdict)


def test_verdict_records_the_rule_it_applied():
    """The rule travels with the verdict, so a legend can state it."""
    verdict, _ = a3_verdict(
        _candidates([{"lineage": "v1", "n_hosts": 2, "host_metadata_complete": 1.0}]),
        _gated(["v1"], [True]),
        CFG,
    )
    assert verdict["rule"]["min_eligible_lineages"] == 2
    assert verdict["rule"]["source"] == "config/evolution.yaml:a3_audit"


# --- host breadth ---------------------------------------------------------


def _tables(host_species, detection="positive"):
    return {
        "detections": pd.DataFrame(
            {"virus_id": ["v1"] * len(host_species),
             "library_id": [f"L{i}" for i in range(len(host_species))],
             "detection": [detection] * len(host_species)}
        ),
        "libraries": pd.DataFrame(
            {"library_id": [f"L{i}" for i in range(len(host_species))],
             "host_id": [f"H{i}" for i in range(len(host_species))]}
        ),
        "hosts": pd.DataFrame(
            {"host_id": [f"H{i}" for i in range(len(host_species))],
             "host_species_resolved": host_species}
        ),
    }


def test_pooled_and_unknown_libraries_contribute_no_host():
    breadth = host_breadth_table(_tables(["mixed", "unknown", "Rhinolophus sinicus"]))
    row = breadth.set_index("virus_id").loc["v1"]
    assert row["n_hosts"] == 1
    assert row["n_positive_libraries"] == 3
    assert row["host_metadata_complete"] == pytest.approx(1 / 3)


def test_lineage_seen_only_in_mixed_pools_reports_zero_hosts():
    breadth = host_breadth_table(_tables(["mixed", "mixed"]))
    assert breadth.set_index("virus_id").loc["v1", "n_hosts"] == 0


def test_negatives_do_not_count_toward_breadth():
    breadth = host_breadth_table(_tables(["Myotis davidii", "Pipistrellus abramus"],
                                         detection="negative"))
    assert breadth.empty


def test_audit_candidates_defaults_missing_breadth_to_zero():
    selection_table = pd.DataFrame(
        {"lineage": ["v1", "v9"], "family": ["Coronaviridae"] * 2,
         "n_sequences": [12, 11], "median_length": [900, 800],
         "n_libraries_detected": [4, 0]}
    )
    audit = audit_candidates(selection_table, _tables(["Myotis davidii", "Rousettus leschenaultii"]))
    indexed = audit.set_index("lineage")
    assert indexed.loc["v1", "n_hosts"] == 2
    # v9 has sequence but no positive detections: breadth is 0, not missing.
    assert indexed.loc["v9", "n_hosts"] == 0
    assert indexed.loc["v9", "host_metadata_complete"] == 0.0


def test_audit_runs_on_the_synthetic_canonical_tables(tables):
    """Smoke test against the real canonical schema, not a hand-built frame."""
    breadth = host_breadth_table(tables)
    assert set(breadth.columns) == {
        "virus_id", "n_hosts", "n_positive_libraries", "host_metadata_complete"
    }
    assert (breadth["n_hosts"] >= 0).all()
    assert (breadth["host_metadata_complete"].between(0.0, 1.0)).all()


def test_verdict_is_json_serializable():
    """The verdict is written to JSON and read back by the reporting layer.

    It is returned separately from the audit table precisely so a DataFrame
    cannot end up inside it; this pins that contract.
    """
    import json

    verdict, table = a3_verdict(
        _candidates([{"lineage": "v1", "n_hosts": 2, "host_metadata_complete": 1.0}]),
        _gated(["v1"], [True]),
        CFG,
    )
    assert isinstance(table, pd.DataFrame)
    json.dumps(verdict)  # raises TypeError if a frame or numpy scalar leaks in


def test_counts_name_what_they_actually_count():
    """`n_lineages_with_sequence` counts candidates that cleared sequence
    selection, not every lineage in the dataset."""
    verdict, _ = a3_verdict(
        _candidates([
            {"lineage": "v1", "n_hosts": 2, "host_metadata_complete": 1.0},
            {"lineage": "v2", "n_hosts": 2, "host_metadata_complete": 1.0},
        ]),
        _gated(["v1", "v2"], [True, True]),
        CFG,
    )
    assert verdict["counts"]["n_lineages_with_sequence"] == 2
    assert "n_candidate_lineages" not in verdict["counts"]
    assert "lineage_exclusions" in verdict_markdown(verdict)


# --- habitat contrast configuration ---------------------------------------


def test_habitat_contrast_defaults_to_settlement_vs_wild():
    from sieve.quantify.matrix import habitat_contrast
    assert habitat_contrast({}) == ("settlement", "wild")


def test_habitat_contrast_is_configurable():
    """A residential-vs-agricultural dataset estimates a different quantity."""
    from sieve.quantify.matrix import habitat_contrast
    cfg = {"habitat_contrast": {"exposed": "settlement", "reference": "agricultural"}}
    assert habitat_contrast(cfg) == ("settlement", "agricultural")


def test_habitat_contrast_rejects_a_degenerate_pair():
    from sieve.quantify.matrix import habitat_contrast
    cfg = {"habitat_contrast": {"exposed": "wild", "reference": "wild"}}
    with pytest.raises(ValueError, match="two distinct habitat levels"):
        habitat_contrast(cfg)


def test_shipped_config_contrast_levels_exist_in_the_vocabulary():
    """The configured pair must be levels harmonization can actually produce."""
    from sieve.core.config import load_config
    from sieve.quantify.matrix import habitat_contrast
    exposed, reference = habitat_contrast(load_config("viral_filters"))
    vocab = set((load_config("metadata_mapping")["vocabularies"]["habitat"]) or {})
    assert exposed in vocab, f"{exposed} is not a habitat category"
    assert reference in vocab, f"{reference} is not a habitat category"


# --- GenBank query file ----------------------------------------------------


def test_accession_range_expands():
    from sieve.acquire.run import expand_accession_range
    got = expand_accession_range("PV605111-PV605345")
    assert len(got) == 235
    assert got[0] == "PV605111" and got[-1] == "PV605345"


def test_non_range_lines_are_not_mistaken_for_ranges():
    from sieve.acquire.run import expand_accession_range
    assert expand_accession_range("txid76803[Organism:exp] AND 1000:30000[SLEN]") is None
    assert expand_accession_range("NC_004718.3") is None
    assert expand_accession_range("PV605345-PV605111") is None      # reversed
    assert expand_accession_range("AB1-XY9") is None                # prefix mismatch


def test_accession_pattern_separates_accessions_from_queries():
    from sieve.acquire.run import ACCESSION_RE
    assert ACCESSION_RE.match("PV605111")
    assert ACCESSION_RE.match("NC_004718.3")
    assert not ACCESSION_RE.match("txid76803[Organism:exp]")
    assert not ACCESSION_RE.match("Rodent astrovirus 1")


def test_shipped_query_file_parses_into_usable_lines():
    """Every non-comment line must be a range, an accession or a query."""
    from pathlib import Path

    from sieve.acquire.run import ACCESSION_RE, expand_accession_range
    lines = [
        ln.strip() for ln in Path("config/genbank_queries.txt").read_text().splitlines()
        if ln.strip() and not ln.startswith("#")
    ]
    assert lines, "the query file is empty; the evolutionary workflow would be skipped"
    kinds = {"range": 0, "accession": 0, "query": 0}
    for ln in lines:
        if expand_accession_range(ln) is not None:
            kinds["range"] += 1
        elif ACCESSION_RE.match(ln):
            kinds["accession"] += 1
        else:
            assert "[" in ln and "]" in ln, f"not a usable Entrez query: {ln}"
            kinds["query"] += 1
    assert kinds["range"] >= 1, "the study's own deposited accessions are missing"
    assert kinds["query"] >= 10, "too few homolog queries to support selection analysis"


def test_query_families_are_eligible_in_the_filter():
    """A homolog query for a family the model excludes would be wasted effort."""
    from sieve.core.config import load_config
    families = set(load_config("viral_filters")["lineage_eligibility"]["mammal_associated_families"])
    for needed in ("Hantaviridae", "Arenaviridae", "Arteriviridae", "Hepeviridae"):
        assert needed in families, f"{needed} is queried for but not modelled"
