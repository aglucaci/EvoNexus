#!/usr/bin/env python
"""Design analysis for the settlement-versus-wild contrast.

Two studies, both run on synthetic deposits whose parameters are stated in
``config/simulation.yaml``:

``recover``
    Fit deposits generated from known parameters and compare the posterior
    against the number that produced the data. This checks the estimator,
    not the deposits: if it does not recover a known effect, nothing else
    here means anything.

``design``
    Sweep the parameters a depositor controls -- libraries per arm, host
    overlap, screening completeness -- and record how often the analysis
    would detect an effect of a stated size, and how often the gates would
    let it be reported. This is the question "what would a deposit have to
    look like", answered by simulation because no real deposit answers it.

Neither study produces an estimate of the real habitat effect, and no output
of this script may be reported as one. Every row carries ``synthetic=True``.

Usage:
    python scripts/simulate_study.py recover --replicates 40
    python scripts/simulate_study.py design --replicates 30
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

from sieve.bayesian.design import build_design  # noqa: E402
from sieve.bayesian.fallback import sample  # noqa: E402
from sieve.simulation import SimulationParameters, generate_deposit  # noqa: E402

OUT = ROOT / "results" / "simulation"
CONFIG = ROOT / "config" / "simulation.yaml"

# A reduced ladder: the habitat term plus the structure that competes with it.
# The host x family interaction is dropped because the synthetic families are
# arbitrary, and including it would flatter the estimator.
TERMS = ["intercept", "virus_lineage", "host", "site", "batch", "depth", "habitat"]


def load_config() -> dict:
    return yaml.safe_load(CONFIG.read_text())


def fit_once(frame: pd.DataFrame, priors: dict, draws: int, tune: int,
             chains: int, seed: int) -> dict:
    """Fit one synthetic deposit and return the habitat posterior summary."""
    modelled = frame.dropna(subset=["y"]).copy()        # the third state never enters
    design = build_design(modelled, TERMS, model_name="synthetic")
    post = sample(design, priors, draws=draws, tune=tune, chains=chains,
                  seed=seed, store_log_lik=False)
    names = post["coefficient_names"]
    if "habitat" not in names:
        raise RuntimeError("the fitted design carries no habitat term")
    # beta is (chains, draws, coefficients); pool the chains.
    beta = np.asarray(post["beta"])[..., names.index("habitat")].ravel()
    lo, hi = np.percentile(beta, [2.5, 97.5])
    return {
        "beta_mean": float(beta.mean()),
        "beta_lo": float(lo),
        "beta_hi": float(hi),
        "excludes_zero": bool(lo > 0 or hi < 0),
        "p_direction": float(max((beta > 0).mean(), (beta < 0).mean())),
        "n_modelled_cells": len(modelled),
    }


def gates_would_pass(frame: pd.DataFrame, cfg: dict) -> dict:
    """The two gates a design sweep can move: exposure (G4) and overlap (G5).

    These mirror the thresholds in config/qc_gates.yaml. They are recomputed
    here rather than imported because the synthetic frame has no QC layer; the
    thresholds themselves are read from the real gate config so the two cannot
    drift apart.
    """
    lib = frame.drop_duplicates("library_id")[["library_id", "host_species", "U"]]
    n_min_arm = int(min((lib["U"] == 1).sum(), (lib["U"] == 0).sum()))
    poles = lib.groupby("host_species")["U"].nunique()
    shared = set(poles[poles > 1].index)
    overlap = float(lib["host_species"].isin(shared).mean())
    return {
        "min_arm_libraries": n_min_arm,
        "G4_pass": n_min_arm >= cfg["gate_mirror"]["min_libraries_per_pole"],
        "overlap_fraction": overlap,
        "G5_pass": overlap >= cfg["gate_mirror"]["min_overlap_fraction"],
    }


def run_recover(args, cfg, priors) -> pd.DataFrame:
    base = cfg["recovery"]["base"]
    rows = []
    for r in range(args.replicates):
        for beta in cfg["recovery"]["beta_U_grid"]:
            p = SimulationParameters(**base, beta_U=beta, seed=1000 + r)
            frame, truth = generate_deposit(p)
            fit = fit_once(frame, priors, args.draws, args.tune, args.chains, 7000 + r)
            rows.append({
                "synthetic": True, "replicate": r, "beta_U_true": beta,
                "delta_true": truth["contrast_probability_difference"],
                "covered": bool(fit["beta_lo"] <= beta <= fit["beta_hi"]),
                **fit,
            })
        print(f"  recover: replicate {r + 1}/{args.replicates}", file=sys.stderr)
    return pd.DataFrame(rows)


def run_design(args, cfg, priors) -> pd.DataFrame:
    base = dict(cfg["design"]["base"])
    rows = []
    grid = [(n, ov, b)
            for n in cfg["design"]["libraries_per_arm_grid"]
            for ov in cfg["design"]["host_overlap_grid"]
            for b in cfg["design"]["beta_U_grid"]]
    for k, (n_arm, overlap, beta) in enumerate(grid, 1):
        for r in range(args.replicates):
            p = SimulationParameters(**base, n_libraries=2 * n_arm, frac_exposed=0.5,
                                     host_overlap=overlap, beta_U=beta, seed=5000 + r)
            frame, truth = generate_deposit(p)
            gates = gates_would_pass(frame, cfg)
            fit = fit_once(frame, priors, args.draws, args.tune, args.chains, 9000 + r)
            rows.append({
                "synthetic": True, "libraries_per_arm": n_arm,
                "host_overlap_target": overlap, "beta_U_true": beta,
                "delta_true": truth["contrast_probability_difference"],
                "replicate": r, **gates, **fit,
            })
        print(f"  design: cell {k}/{len(grid)} "
              f"(n={n_arm}, overlap={overlap}, beta={beta})", file=sys.stderr)
    return pd.DataFrame(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("study", choices=["recover", "design"])
    ap.add_argument("--replicates", type=int, default=30)
    ap.add_argument("--draws", type=int, default=600)
    ap.add_argument("--tune", type=int, default=600)
    ap.add_argument("--chains", type=int, default=2)
    args = ap.parse_args()

    cfg = load_config()
    priors = yaml.safe_load((ROOT / "config" / "priors.yaml").read_text())
    priors = priors["variants"][priors["default"]]

    OUT.mkdir(parents=True, exist_ok=True)
    print(f"running the {args.study} study ({args.replicates} replicates)", file=sys.stderr)
    table = run_recover(args, cfg, priors) if args.study == "recover" \
        else run_design(args, cfg, priors)

    path = OUT / f"{args.study}.parquet"
    table.to_parquet(path, index=False)
    record = {
        "synthetic": True,
        "study": args.study,
        "replicates": args.replicates,
        "sampler": {"engine": "polya_gamma_gibbs", "draws": args.draws,
                    "tune": args.tune, "chains": args.chains},
        "terms": TERMS,
        "config": cfg,
        "n_rows": len(table),
        "warning": ("Synthetic data. These rows describe the behaviour of the "
                    "estimator and the requirements of a deposit design. None "
                    "of them is an estimate of a real habitat effect."),
    }
    (OUT / f"run_record_{args.study}.json").write_text(json.dumps(record, indent=2))
    print(json.dumps({"wrote": str(path), "rows": len(table)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
