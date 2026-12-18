"""The synthetic generator, and the boundary it must not cross.

These tests exist for two reasons. The ordinary one is that a generator whose
truth is wrong makes every design conclusion wrong. The other is that
synthetic data in a repository that also holds real results is a hazard, so
the properties that keep the two apart are asserted here rather than left to
convention.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

from sieve.simulation import SimulationParameters, generate_deposit  # noqa: E402


def test_the_same_seed_gives_the_same_deposit():
    a, ta = generate_deposit(SimulationParameters(n_libraries=40, n_lineages=10, seed=7))
    b, tb = generate_deposit(SimulationParameters(n_libraries=40, n_lineages=10, seed=7))
    pd.testing.assert_frame_equal(a, b)
    assert ta["contrast_probability_difference"] == tb["contrast_probability_difference"]


def test_a_different_seed_gives_a_different_deposit():
    a, _ = generate_deposit(SimulationParameters(n_libraries=40, n_lineages=10, seed=7))
    b, _ = generate_deposit(SimulationParameters(n_libraries=40, n_lineages=10, seed=8))
    assert not a["y"].equals(b["y"])


def test_an_unscreened_cell_is_missing_and_never_a_zero():
    frame, truth = generate_deposit(
        SimulationParameters(n_libraries=60, n_lineages=20,
                             screening_completeness=0.5, seed=11))
    assert truth["n_unassessable"] > 0
    assert frame["y"].isna().sum() == truth["n_unassessable"]
    # The three states must stay three: NaN is not 0.
    assert set(frame["y"].dropna().unique()) <= {0.0, 1.0}


def test_full_screening_leaves_no_missing_cells():
    frame, truth = generate_deposit(
        SimulationParameters(n_libraries=40, n_lineages=10,
                             screening_completeness=1.0, seed=3))
    assert truth["n_unassessable"] == 0
    assert not frame["y"].isna().any()


@pytest.mark.parametrize("target", [0.3, 0.6, 0.9])
def test_the_requested_host_overlap_is_the_overlap_produced(target):
    """The sweep varies overlap, so overlap must mean what it says."""
    realized = []
    for seed in range(8):
        _, truth = generate_deposit(
            SimulationParameters(n_libraries=200, n_lineages=5,
                                 host_overlap=target, seed=seed))
        realized.append(truth["host_overlap_realized"])
    assert abs(float(np.mean(realized)) - target) < 0.08


def test_the_stated_truth_matches_the_data_it_generated():
    """The ground-truth contrast must be the estimand, not expit(mu+beta)-expit(mu).

    Checked by generating a very large deposit at full screening and comparing
    the stated truth against the realised difference in detection rates, which
    converges to it when the arms are balanced and large.
    """
    p = SimulationParameters(n_libraries=4000, n_lineages=40, n_hosts=18,
                             host_overlap=1.0, sigma_site=0.0, sigma_batch=0.0,
                             gamma_depth=0.0, depth_median_exposed=2e7,
                             depth_median_unexposed=2e7, beta_U=0.5, seed=42)
    frame, truth = generate_deposit(p)
    empirical = (frame.loc[frame["U"] == 1, "y"].mean()
                 - frame.loc[frame["U"] == 0, "y"].mean())
    assert abs(empirical - truth["contrast_probability_difference"]) < 0.004


def test_a_zero_effect_generates_a_zero_contrast():
    _, truth = generate_deposit(SimulationParameters(beta_U=0.0, seed=5))
    assert truth["contrast_probability_difference"] == 0.0


def test_every_synthetic_artifact_is_flagged_as_synthetic():
    """Nothing generated here may travel without saying what it is."""
    frame, truth = generate_deposit(SimulationParameters(n_libraries=20, n_lineages=5))
    assert truth["synthetic"] is True
    assert "synthetic" in frame.columns
    assert frame["synthetic"].all()
    # Library and lineage identifiers must not be mistakable for real ones.
    assert frame["library_id"].str.startswith("SYN-").all()
    assert frame["virus_unit"].str.startswith("synthetic_").all()
    assert frame["host_species"].str.startswith("Synthetic_host_").all()


def test_no_synthetic_output_is_written_beside_a_real_deposit():
    """Synthetic results live under results/simulation and nowhere else."""
    results = ROOT / "results"
    if not results.exists():
        pytest.skip("no results directory in this checkout")
    for parquet in results.glob("*/**/*.parquet"):
        if "simulation" in parquet.parts:
            continue
        try:
            cols = pd.read_parquet(parquet).columns
        except Exception:
            continue
        assert "synthetic" not in cols, (
            f"{parquet.relative_to(ROOT)} carries a synthetic column; "
            "synthetic rows must never enter a real deposit's results"
        )


def test_the_mirrored_gate_thresholds_match_the_real_gate_config():
    """The sweep scores synthetic deposits by the real thresholds.

    They are duplicated in config/simulation.yaml because the synthetic frame
    has no QC layer to read them from. This test is what stops the duplicate
    from drifting into a more flattering number.
    """
    sim = yaml.safe_load((ROOT / "config" / "simulation.yaml").read_text())
    gates = yaml.safe_load((ROOT / "config" / "qc_gates.yaml").read_text())
    g = gates["gates"] if "gates" in gates else gates
    assert sim["gate_mirror"]["min_libraries_per_pole"] == \
        g["G4"]["thresholds"]["min_libraries_per_habitat"]
    assert sim["gate_mirror"]["min_overlap_fraction"] == \
        g["G5"]["thresholds"]["min_overlap_library_fraction"]


def test_bad_parameters_are_refused():
    for bad in (
        {"frac_exposed": 0.0},
        {"frac_exposed": 1.0},
        {"host_overlap": 1.5},
        {"screening_completeness": 0.0},
        {"missingness": "whatever"},
        {"n_hosts": 1},
    ):
        with pytest.raises(ValueError):
            generate_deposit(SimulationParameters(**bad))
