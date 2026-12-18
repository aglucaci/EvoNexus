"""Stratum-level habitat contrast for Sun et al. 2024 (Shandong).

This deposit is NOT part of the library-level pipeline and its result must not
be pooled with He or Xiang. The unit here is a published habitat stratum, not
a sequencing library, so the quantity estimated is the probability that an
*animal* screened in a habitat tests positive for a pathogen -- not the
probability that a library carries a lineage. The two are different estimands
over different denominators and only look alike written down.

What makes it worth fitting at all is that Table 1 publishes all three states
this project insists on: positives, the number of animals actually screened,
and one explicit "no testing was conducted" that is carried as `unassessable`
and dropped from the likelihood rather than read as a zero.

Run:  PYTHONPATH=scripts python scripts/analyze_shandong.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20250101
OUT = Path("results/shandong_vector_surveillance")
REF, EXPOSED = "non_built", "settlement"


def load() -> pd.DataFrame:
    f = OUT / "processed" / "shandong_table1_detections.parquet"
    d = pd.read_parquet(f)
    # Unassessable cells never enter the likelihood. This is the whole point
    # of the three-state response, and it is one real cell here.
    kept = d[d.detection != "unassessable"].copy()
    kept["n_positive"] = kept["n_positive"].astype(int)
    return kept


def fit(frame: pd.DataFrame) -> dict:
    import arviz as az
    import pymc as pm

    hab = pd.Categorical(frame["habitat"],
                         categories=[REF, "industrial", EXPOSED])
    path = pd.Categorical(frame["pathogen"])
    h_idx, p_idx = hab.codes, path.codes
    n_h, n_p = len(hab.categories), len(path.categories)

    with pm.Model():
        # Pathogen baselines are shrunk towards a common mean: two of the
        # seven have no positives anywhere, and an unpooled intercept for
        # those is unidentified.
        mu = pm.Normal("mu", 0.0, 1.5)
        sigma = pm.HalfNormal("sigma", 1.0)
        z = pm.Normal("z", 0.0, 1.0, shape=n_p)
        alpha = pm.Deterministic("alpha", mu + sigma * z)
        # Habitat is a fixed effect with non_built as the reference level.
        beta = pm.Normal("beta", 0.0, 1.5, shape=n_h - 1)
        beta_full = pm.Deterministic(
            "beta_full", pm.math.concatenate([[0.0], beta]))
        eta = alpha[p_idx] + beta_full[h_idx]
        pm.Binomial("obs", n=frame["n_screened"].to_numpy(),
                    p=pm.math.sigmoid(eta),
                    observed=frame["n_positive"].to_numpy())
        idata = pm.sample(draws=1000, tune=1000, chains=4, cores=1,
                          target_accept=0.9, random_seed=SEED,
                          progressbar=False)

    post = idata.posterior
    a = post["alpha"].values.reshape(-1, n_p)
    b = post["beta_full"].values.reshape(-1, n_h)

    def standardized(level: str) -> np.ndarray:
        """g-computation: every pathogen evaluated as if in this habitat,
        averaged over the pathogen panel, as the library model does."""
        j = list(hab.categories).index(level)
        return 1.0 / (1.0 + np.exp(-(a + b[:, [j]]))).mean(axis=1)

    p_exp, p_ref = standardized(EXPOSED), standardized(REF)
    diff = p_exp - p_ref
    summ = az.summary(idata, var_names=["beta", "mu", "sigma"])
    conv = {
        "max_rhat": float(summ["r_hat"].max()),
        "min_ess_bulk": float(summ["ess_bulk"].min()),
        "min_ess_tail": float(summ["ess_tail"].min()),
    }
    conv["passes"] = bool(conv["max_rhat"] <= 1.01
                          and conv["min_ess_bulk"] >= 400
                          and conv["min_ess_tail"] >= 400)

    def hdi(x):
        lo, hi = az.hdi(x, hdi_prob=0.95)
        return float(lo), float(hi)

    lo, hi = hdi(diff)
    return {
        "contrast": {"exposed": EXPOSED, "reference": REF},
        "standardized_exposed": float(p_exp.mean()),
        "standardized_reference": float(p_ref.mean()),
        "difference_mean": float(diff.mean()),
        "hdi_95_low": lo, "hdi_95_high": hi,
        "p_direction": float(max((diff > 0).mean(), (diff < 0).mean())),
        "convergence": conv,
        "n_cells": len(frame),
        "n_unassessable_dropped": 1,
        "draws": {"exposed": p_exp, "reference": p_ref, "difference": diff},
        "levels": list(hab.categories),
        "beta": b,
        "pathogens": list(path.categories),
    }


def main() -> int:
    frame = load()
    res = fit(frame)
    (OUT / "analysis").mkdir(parents=True, exist_ok=True)
    draws = res.pop("draws")
    beta, levels = res.pop("beta"), res["levels"]
    pd.DataFrame(draws).to_parquet(OUT / "analysis" / "contrast_draws.parquet")
    pd.DataFrame(beta, columns=levels).to_parquet(
        OUT / "analysis" / "habitat_log_odds_draws.parquet")
    (OUT / "analysis" / "contrast.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
