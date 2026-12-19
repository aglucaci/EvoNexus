"""End-to-end tests for the evolutionary subworkflow driver.

``run_evolution`` is the function that would produce every selection number in
this project, and until these tests existed it had never executed: no deposit
supplies viral sequences, and neither HyPhy nor IQ-TREE is installed on the
machine the analyses were run on. The audit that decides whether selection may
run was well covered; the pipeline that acts on that decision was not covered
at all.

The external tools are replaced here by a harness that behaves the way the real
ones do at the boundary the pipeline actually depends on — a status string, a
written alignment, a written treefile, a parsed site table. That is enough to
test what the pipeline is for: that an excluded lineage produces no selection
numbers, that a missing tool is recorded rather than worked around, and that
the A3 audit is decided before any selection result exists to be tempted by.

These tests assert pipeline control flow. They do not validate HyPhy or
IQ-TREE, and passing them is not evidence that any selection inference in this
project is correct — no such inference has been run.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from sieve.core.io import write_table
from sieve.evolution import tools
from sieve.evolution.pipeline import run_evolution

LINEAGES = [f"lineage_{i:02d}" for i in range(10)]
FAMILY = "Coronaviridae"          # must be in config/evolution.yaml focal_families


# ---------------------------------------------------------------------------
# synthetic canonical tables and sequences
# ---------------------------------------------------------------------------
def _canonical(processed: Path, lineages=LINEAGES, hosts_per_lineage: int = 3) -> None:
    """Write the five canonical tables the pipeline reads.

    Each lineage is detected positive in ``hosts_per_lineage`` libraries, each
    belonging to a different resolved host species, so the A3 audit's
    ``min_hosts_per_lineage`` rule has something real to count.
    """
    n_hosts = max(hosts_per_lineage, 1)
    hosts = pd.DataFrame({
        "host_id": [f"H{i}" for i in range(n_hosts)],
        "host_species_resolved": [f"Rhinolophus_sp{i}" for i in range(n_hosts)],
    })
    libraries = pd.DataFrame({
        "library_id": [f"L{i}" for i in range(n_hosts)],
        "host_id": [f"H{i}" for i in range(n_hosts)],
        "site_id": ["S0"] * n_hosts,
        "habitat_class": ["wild"] * n_hosts,
    })
    sites = pd.DataFrame({"site_id": ["S0"], "habitat_class": ["wild"]})
    viruses = pd.DataFrame({
        "virus_id": list(lineages),
        "virus_family": [FAMILY] * len(lineages),
    })
    detections = pd.DataFrame([
        {"library_id": f"L{i}", "virus_id": lin, "detection": "positive"}
        for lin in lineages for i in range(n_hosts)
    ])
    for name, df in (("sites", sites), ("hosts", hosts), ("libraries", libraries),
                     ("viruses", viruses), ("detections", detections)):
        write_table(df, processed / name)


def _sequences(path: Path, lineages=LINEAGES, n_seqs: int = 12,
               length: int = 600, divergence: float = 0.08) -> Path:
    """Aligned, equal-length sequences with an approximately known divergence.

    Every ``step``-th site is varied across sequences, which puts the mean
    uncorrected p-distance near ``divergence`` — enough for the eligibility
    gate's divergence window to be exercised from both sides.
    """
    base = "ATG" * (length // 3)
    step = max(int(1 / divergence), 1) if divergence > 0 else length + 1
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for lin in lineages:
            for s in range(n_seqs):
                seq = list(base)
                for pos in range(s % step, length, step):
                    seq[pos] = "ACGT"[(pos + s) % 4]
                fh.write(f">{lin}|seq{s}\n{''.join(seq)}\n")
    return path


# ---------------------------------------------------------------------------
# a harness standing in for mafft, iqtree2 and hyphy
# ---------------------------------------------------------------------------
class FakeTools:
    """Records every external call and fabricates the minimum the driver reads."""

    def __init__(self, monkeypatch, *, available=("mafft", "iqtree2", "hyphy"),
                 recombination_breakpoints: int = 0, n_significant: int = 3,
                 out_dir: Path | None = None):
        self.calls: list[tuple[str, str]] = []
        self.audit_present_at_selection: list[bool] = []
        self._available = set(available)
        self._breakpoints = recombination_breakpoints
        self._n_significant = n_significant
        self._out = out_dir
        monkeypatch.setattr(tools, "tool_available", self._tool_available)
        monkeypatch.setattr(tools, "run_mafft", self._mafft)
        monkeypatch.setattr(tools, "run_iqtree", self._iqtree)
        monkeypatch.setattr(tools, "run_hyphy", self._hyphy)
        monkeypatch.setattr(tools, "parse_hyphy_sites", self._parse)

    def _tool_available(self, name: str) -> bool:
        return name in self._available

    def _mafft(self, input_fasta, output_fasta, args=None):
        self.calls.append(("mafft", str(input_fasta)))
        if "mafft" not in self._available:
            return {"status": "tool_missing", "remedy": "install mafft"}
        # The inputs are already equal length, so copying is a valid alignment.
        Path(output_fasta).write_text(Path(input_fasta).read_text(), encoding="utf-8")
        return {"status": "ok"}

    def _iqtree(self, alignment, prefix, model="MFP", bootstrap=1000, extra=None):
        self.calls.append(("iqtree2", str(alignment)))
        if "iqtree2" not in self._available:
            return {"status": "tool_missing", "remedy": "install iqtree2"}
        treefile = Path(f"{prefix}.treefile")
        treefile.parent.mkdir(parents=True, exist_ok=True)
        treefile.write_text("(seq0:0.1,seq1:0.1);\n", encoding="utf-8")
        return {"status": "ok", "treefile": str(treefile)}

    def _hyphy(self, method, alignment, tree, json_path):
        self.calls.append((method, str(alignment)))
        if method != "gard" and self._out is not None:
            # The audit must already be on disk before any selection test runs.
            self.audit_present_at_selection.append(
                (Path(self._out) / "a3_audit.json").exists()
            )
        if "hyphy" not in self._available:
            return {"status": "tool_missing", "remedy": "install hyphy"}
        Path(json_path).parent.mkdir(parents=True, exist_ok=True)
        Path(json_path).write_text("{}", encoding="utf-8")
        return {"status": "ok"}

    def _parse(self, json_path, method, p_threshold=0.05):
        if method == "GARD":
            return {"status": "ok", "test_result": {"breakpoints": self._breakpoints}}
        return {"status": "ok", "n_sites": 200,
                "n_significant": self._n_significant, "p_threshold": p_threshold}

    def methods_run(self) -> set[str]:
        return {m for m, _ in self.calls} - {"mafft", "iqtree2", "gard"}


@pytest.fixture
def processed(tmp_path) -> Path:
    out = tmp_path / "processed"
    _canonical(out)
    return out


def _status(out: Path) -> dict:
    return json.loads((out / "evolution_status.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# no sequences: the only path this project has ever actually taken
# ---------------------------------------------------------------------------
def test_without_sequences_the_run_is_not_run_and_claims_nothing(processed, tmp_path):
    out = tmp_path / "evolution"
    payload = run_evolution(processed, None, out)

    assert payload["status"] == "not_run"
    assert "no viral sequence file" in payload["reason"]
    assert _status(out)["status"] == "not_run"
    # Nothing downstream may exist: no audit, no selection table, no results.
    for artefact in ("a3_audit.json", "selection_results.parquet",
                     "evolution_lineage_results.parquet"):
        assert not (out / artefact).exists(), f"{artefact} written on a not_run"


def test_a_missing_sequence_file_is_the_same_as_none(processed, tmp_path):
    out = tmp_path / "evolution"
    payload = run_evolution(processed, tmp_path / "absent.fasta", out)
    assert payload["status"] == "not_run"


# ---------------------------------------------------------------------------
# missing tools are recorded, never worked around
# ---------------------------------------------------------------------------
def test_a_missing_aligner_excludes_every_lineage_and_is_named(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    fake = FakeTools(monkeypatch, available=(), out_dir=out)

    payload = run_evolution(processed, fa, out)

    assert "mafft" in payload["missing_tools"]
    assert payload["n_selection_eligible"] == 0
    results = pd.read_parquet(out / "evolution_lineage_results.parquet")
    assert len(results) == len(LINEAGES)
    assert (results["alignment_status"] == "tool_missing").all()
    assert results["excluded_reason"].notna().all()
    # No tree was attempted and no selection ran.
    assert fake.methods_run() == set()
    sites = pd.read_parquet(out / "selection_results.parquet")
    assert sites.empty


def test_a_missing_tree_builder_stops_the_lineage_before_the_gate(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    FakeTools(monkeypatch, available=("mafft", "hyphy"), out_dir=out)

    run_evolution(processed, fa, out)

    results = pd.read_parquet(out / "evolution_lineage_results.parquet")
    assert (results["tree_status"] == "tool_missing").all()
    # selection_eligible is never even evaluated for these lineages
    assert results.get("selection_eligible", pd.Series(dtype=object)).isna().all()


def test_missing_hyphy_withholds_selection_because_recombination_is_unassessable(
        processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    FakeTools(monkeypatch, available=("mafft", "iqtree2"), out_dir=out)

    payload = run_evolution(processed, fa, out)

    assert payload["n_selection_eligible"] == 0
    results = pd.read_parquet(out / "evolution_lineage_results.parquet")
    reasons = " ".join(results["selection_exclusion_reasons"].astype(str))
    assert "recombination could not be assessed" in reasons
    assert "hyphy" in payload["missing_tools"]


# ---------------------------------------------------------------------------
# the audit governs the selection tests
# ---------------------------------------------------------------------------
def test_path_a_runs_only_the_enabled_analyses(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    fake = FakeTools(monkeypatch, out_dir=out)

    payload = run_evolution(processed, fa, out)

    verdict = payload["a3_audit"]
    assert verdict["path"] == "A", verdict["counts"]
    assert verdict["run_selection"] is True
    # FEL, MEME and BUSTED are enabled in config; aBSREL is not.
    assert fake.methods_run() == {"FEL", "MEME", "BUSTED"}
    sites = pd.read_parquet(out / "selection_results.parquet")
    assert set(sites["method"]) == {"FEL", "MEME", "BUSTED"}
    assert (~sites["underpowered"]).all()


def test_path_b_withholds_every_selection_number(tmp_path, monkeypatch):
    """Too few lineages to license Aim 3: eligible lineages, zero results."""
    processed = tmp_path / "processed"
    few = LINEAGES[:3]                      # below min_eligible_lineages (8)
    _canonical(processed, lineages=few)
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta", lineages=few)
    fake = FakeTools(monkeypatch, out_dir=out)

    payload = run_evolution(processed, fa, out)

    verdict = payload["a3_audit"]
    assert verdict["path"] == "B"
    assert verdict["run_selection"] is False
    # The lineages cleared the eligibility gate ...
    assert payload["n_selection_eligible"] == len(few)
    # ... and still no selection test ran and no row was written.
    assert fake.methods_run() == set()
    assert pd.read_parquet(out / "selection_results.parquet").empty


def test_a_single_host_per_lineage_cannot_license_a_cross_host_comparison(
        tmp_path, monkeypatch):
    processed = tmp_path / "processed"
    _canonical(processed, hosts_per_lineage=1)
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    fake = FakeTools(monkeypatch, out_dir=out)

    payload = run_evolution(processed, fa, out)

    assert payload["a3_audit"]["path"] == "B"
    assert fake.methods_run() == set()


def test_the_audit_is_on_disk_before_any_selection_test_runs(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    fake = FakeTools(monkeypatch, out_dir=out)

    run_evolution(processed, fa, out)

    assert fake.audit_present_at_selection, "no selection test ran; the order is untested"
    assert all(fake.audit_present_at_selection), (
        "a selection test ran before the A3 audit was written"
    )


# ---------------------------------------------------------------------------
# the eligibility gate
# ---------------------------------------------------------------------------
def test_detected_recombination_withholds_selection(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    fake = FakeTools(monkeypatch, recombination_breakpoints=2, out_dir=out)

    payload = run_evolution(processed, fa, out)

    results = pd.read_parquet(out / "evolution_lineage_results.parquet")
    assert (results["recombination_status"] == "detected").all()
    assert payload["n_selection_eligible"] == 0
    reasons = " ".join(results["selection_exclusion_reasons"].astype(str))
    assert "recombination detected" in reasons
    assert fake.methods_run() == set()


def test_too_little_divergence_is_an_exclusion_not_a_result(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta", divergence=0.0)   # identical sequences
    fake = FakeTools(monkeypatch, out_dir=out)

    payload = run_evolution(processed, fa, out)

    assert payload["n_selection_eligible"] == 0
    results = pd.read_parquet(out / "evolution_lineage_results.parquet")
    reasons = " ".join(results["selection_exclusion_reasons"].astype(str))
    assert "below" in reasons and "divergence" in reasons
    assert fake.methods_run() == set()


def test_too_few_sequences_never_reaches_the_aligner(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    # min_sequences_per_lineage is 8; five cannot be selected at all.
    fa = _sequences(tmp_path / "seqs.fasta", n_seqs=5)
    fake = FakeTools(monkeypatch, out_dir=out)

    payload = run_evolution(processed, fa, out)

    assert payload["status"] == "no_lineages"
    excluded = pd.read_parquet(out / "lineage_exclusions.parquet")
    assert len(excluded) == len(LINEAGES)
    assert fake.calls == []


def test_a_non_focal_family_is_excluded_by_name(processed, tmp_path, monkeypatch):
    write_table(
        pd.DataFrame({"virus_id": LINEAGES, "virus_family": ["Picornaviridae"] * len(LINEAGES)}),
        processed / "viruses",
    )
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    FakeTools(monkeypatch, out_dir=out)

    run_evolution(processed, fa, out)

    excluded = pd.read_parquet(out / "lineage_exclusions.parquet")
    assert len(excluded) == len(LINEAGES)
    assert excluded["reason"].str.contains("not in the focal list").all()


# ---------------------------------------------------------------------------
# what the run records about itself
# ---------------------------------------------------------------------------
def test_the_run_record_names_the_missing_tools(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    FakeTools(monkeypatch, available=("mafft", "iqtree2"), out_dir=out)

    run_evolution(processed, fa, out)

    record = json.loads((out / "run_record_evolution.json").read_text(encoding="utf-8"))
    text = json.dumps(record)
    assert "hyphy" in text
    assert "not approximated" in text


def test_the_audit_markdown_states_the_rule_it_applied(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    FakeTools(monkeypatch, out_dir=out)

    run_evolution(processed, fa, out)

    md = (out / "a3_audit.md").read_text(encoding="utf-8")
    assert "Path A" in md or "path A" in md
    assert "8" in md          # min_eligible_lineages, as configured


def test_a_synthetic_run_is_labelled_synthetic(processed, tmp_path, monkeypatch):
    out = tmp_path / "evolution"
    fa = _sequences(tmp_path / "seqs.fasta")
    FakeTools(monkeypatch, out_dir=out)

    payload = run_evolution(processed, fa, out, synthetic=True)

    assert payload["synthetic"] is True
