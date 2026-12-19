"""Design analysis: the two simulation studies, as library code.

Two studies, both run on synthetic deposits whose parameters are stated in
``config/simulation.yaml``:

``recover``
    Fit deposits generated from known parameters and compare the posterior
    against the number that produced the data. This checks the estimator, not
    the deposits: if it does not recover a known effect, nothing else here
    means anything.

``design``
    Sweep the parameters a depositor controls -- libraries per arm, host
    overlap -- and record how often the analysis would detect an effect of a
    stated size, and how often the gates would let it be reported. This is the
    question "what would a deposit have to look like", answered by simulation
    because no real deposit answers it.

Neither study produces an estimate of the real habitat effect, and no output
of this module may be reported as one. Every row carries ``synthetic=True``.

This lives in the package rather than in a script because its outputs are
cited in the manuscript, and anything cited there has to be reachable through
the same CLI, run record and overwrite guard as every other stage.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml

from sieve.bayesian.design import build_design
from sieve.bayesian.fallback import sample
from sieve.simulation.generate import SimulationParameters, generate_deposit

STUDIES = ("recover", "design")

# A reduced ladder: the habitat term plus the structure that competes with it.
# The host x family interaction is dropped because the synthetic families are
# arbitrary, and including it would flatter the estimator.
TERMS = ["intercept", "virus_lineage", "host", "site", "batch", "depth", "habitat"]

WARNING = (
    "Synthetic data. These rows describe the behaviour of the estimator and "
    "the requirements of a deposit design. None of them is an estimate of a "
    "real habitat effect."
)


@dataclass(frozen=True)
class StudySettings:
    """Sampler settings for a study run."""

    replicates: int = 30
    draws: int = 600
    tune: int = 600
    chains: int = 2

    def __post_init__(self) -> None:
        for field in ("replicates", "draws", "tune", "chains"):
            if getattr(self, field) < 1:
                raise ValueError(f"{field} must be at least 1")


def load_simulation_config(path: str | Path) -> dict[str, Any]:
    return yaml.safe_load(Path(path).read_text(encoding="utf-8"))


def fit_once(frame: pd.DataFrame, priors: dict, settings: StudySettings,
             seed: int) -> dict[str, Any]:
    """Fit one synthetic deposit and return the habitat posterior summary."""
    modelled = frame.dropna(subset=["y"]).copy()        # the third state never enters
    design = build_design(modelled, TERMS, model_name="synthetic")
    post = sample(design, priors, draws=settings.draws, tune=settings.tune,
                  chains=settings.chains, seed=seed, store_log_lik=False)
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


def gates_would_pass(frame: pd.DataFrame, cfg: dict) -> dict[str, Any]:
    """The two gates a design sweep can move: exposure (G4) and overlap (G5).

    These mirror the thresholds in ``config/qc_gates.yaml``. They are
    recomputed here rather than imported because the synthetic frame has no QC
    layer; the thresholds themselves are read from the real gate config, and a
    test holds the two in step so they cannot drift apart.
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


def run_recover(cfg: dict, priors: dict, settings: StudySettings,
                progress: Callable[[str], None] | None = None) -> pd.DataFrame:
    base = cfg["recovery"]["base"]
    rows: list[dict[str, Any]] = []
    for r in range(settings.replicates):
        for beta in cfg["recovery"]["beta_U_grid"]:
            p = SimulationParameters(**base, beta_U=beta, seed=1000 + r)
            frame, truth = generate_deposit(p)
            fit = fit_once(frame, priors, settings, 7000 + r)
            rows.append({
                "synthetic": True, "replicate": r, "beta_U_true": beta,
                "delta_true": truth["contrast_probability_difference"],
                "covered": bool(fit["beta_lo"] <= beta <= fit["beta_hi"]),
                **fit,
            })
        if progress:
            progress(f"recover: replicate {r + 1}/{settings.replicates}")
    return pd.DataFrame(rows)


def run_design(cfg: dict, priors: dict, settings: StudySettings,
               progress: Callable[[str], None] | None = None) -> pd.DataFrame:
    base = dict(cfg["design"]["base"])
    rows: list[dict[str, Any]] = []
    grid = [(n, ov, b)
            for n in cfg["design"]["libraries_per_arm_grid"]
            for ov in cfg["design"]["host_overlap_grid"]
            for b in cfg["design"]["beta_U_grid"]]
    for k, (n_arm, overlap, beta) in enumerate(grid, 1):
        for r in range(settings.replicates):
            p = SimulationParameters(**base, n_libraries=2 * n_arm, frac_exposed=0.5,
                                     host_overlap=overlap, beta_U=beta, seed=5000 + r)
            frame, truth = generate_deposit(p)
            gates = gates_would_pass(frame, cfg)
            fit = fit_once(frame, priors, settings, 9000 + r)
            rows.append({
                "synthetic": True, "libraries_per_arm": n_arm,
                "host_overlap_target": overlap, "beta_U_true": beta,
                "delta_true": truth["contrast_probability_difference"],
                "replicate": r, **gates, **fit,
            })
        if progress:
            progress(f"design: cell {k}/{len(grid)} "
                     f"(n={n_arm}, overlap={overlap}, beta={beta})")
    return pd.DataFrame(rows)


def _existing_replicates(record_path: Path) -> int | None:
    try:
        return int(json.loads(record_path.read_text(encoding="utf-8"))["replicates"])
    except (OSError, ValueError, KeyError, TypeError):
        return None


def run_study(
    study: str,
    out_dir: str | Path,
    simulation_config: str | Path,
    priors: dict,
    settings: StudySettings | None = None,
    overwrite: bool = False,
    progress: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Run one study, write its table and run record, and return a summary.

    An existing output produced with a *different* replicate count is not
    overwritten unless ``overwrite`` is set. A longer run finishing quietly
    underneath a shorter one, after the shorter one's numbers have been read
    and written down somewhere, is a real failure mode in this project rather
    than a hypothetical: it happened, and the manuscript carried the stale
    figure until the discrepancy was noticed by hand.
    """
    if study not in STUDIES:
        raise ValueError(f"unknown study {study!r}; expected one of {STUDIES}")
    settings = settings or StudySettings()
    cfg = load_simulation_config(simulation_config)

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    table_path = out / f"{study}.parquet"
    record_path = out / f"run_record_{study}.json"

    if table_path.exists() and not overwrite:
        previous = _existing_replicates(record_path)
        if previous is not None and previous != settings.replicates:
            raise FileExistsError(
                f"{table_path} holds a {previous}-replicate run and this is a "
                f"{settings.replicates}-replicate run. Pass overwrite=True "
                "(--overwrite) to replace it. Anything already written from "
                "the existing file is now stale and must be rechecked."
            )

    runner = run_recover if study == "recover" else run_design
    table = runner(cfg, priors, settings, progress)

    table.to_parquet(table_path, index=False)
    record = {
        "synthetic": True,
        "study": study,
        "replicates": settings.replicates,
        "sampler": {"engine": "polya_gamma_gibbs", "draws": settings.draws,
                    "tune": settings.tune, "chains": settings.chains},
        "terms": TERMS,
        "config": cfg,
        "n_rows": len(table),
        "warning": WARNING,
    }
    record_path.write_text(json.dumps(record, indent=2), encoding="utf-8")
    return {"study": study, "wrote": str(table_path), "rows": len(table),
            "replicates": settings.replicates, "synthetic": True,
            "warning": WARNING}
