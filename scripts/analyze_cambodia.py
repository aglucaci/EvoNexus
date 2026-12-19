"""Stratum-level habitat contrast for the Cambodia rodent-interface deposit.

Like Shandong, and unlike He and Xiang, the unit here is a published habitat
stratum rather than a sequencing library. The quantity estimated is the
probability that an *animal* screened in a habitat tests positive for a
pathogen, not the probability that a library carries a lineage. Those are
different estimands over different denominators and must not be pooled.

Why this deposit can be fitted at all: Table 1 carries a denominator behind
every cell and prints nine screened zeros, so absence is reported rather
than omitted.

Two things differ from the Shandong model.

Season is in the model. The deposit is two seasons and the interfaces are
imbalanced across them in opposite directions -- semi-urban is rainy-heavy
(137 against 89), urban is dry-heavy (114 against 168) -- while arenavirus
is strongly seasonal. Leaving season out would let the habitat term absorb
that imbalance.

The gradient has three levels, not two. `semi_urban` is neither pole and is
kept in the fit so the pathogen baselines use every screened animal, but it
is excluded from the contrast, which is settlement minus non-built.

Unlike the Shandong analysis, the sensitivity variants are produced here
rather than by hand, so `sensitivity.parquet` is reproducible from this
script alone.

Run:  PYTHONPATH=scripts python scripts/analyze_cambodia.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20250101
OUT = Path("results/cambodia_rodent_interfaces")
REF, EXPOSED = "non_built", "settlement"
LEVELS = [REF, "intermediate", EXPOSED]


def load() -> pd.DataFrame:
    d = pd.read_parquet(OUT / "processed" / "cambodia_table1_detections.parquet")
    # Every cell in this deposit was screened, so none is unassessable. The
    # filter is kept so the contract is the same as every other deposit's:
    # an unassessable cell never enters the likelihood.
    kept = d[d.detection != "unassessable"].copy()
    kept["n_positive"] = kept["n_positive"].astype(int)
    kept["n_screened"] = kept["n_screened"].astype(int)
    return kept


def fit(frame: pd.DataFrame, seed: int = SEED) -> dict:
    import arviz as az
    import pymc as pm

    levels = [v for v in LEVELS if v in set(frame["habitat"])]
    hab = pd.Categorical(frame["habitat"], categories=levels)
    path = pd.Categorical(frame["pathogen"])
    seasons = sorted(set(frame["season"]))
    seas = pd.Categorical(frame["season"], categories=seasons)
    h_idx, p_idx, s_idx = hab.codes, path.codes, seas.codes
    n_h, n_p, n_s = len(levels), len(path.categories), len(seasons)

    with pm.Model():
        # Pathogen baselines are shrunk towards a common mean: two of the
        # three are absent outside the settlement arm, and an unpooled
        # intercept for those is weakly identified.
        mu = pm.Normal("mu", 0.0, 1.5)
        sigma = pm.HalfNormal("sigma", 1.0)
        z = pm.Normal("z", 0.0, 1.0, shape=n_p)
        alpha = pm.Deterministic("alpha", mu + sigma * z)
        # Habitat and season are fixed effects, each with its first level as
        # the reference.
        beta = pm.Normal("beta", 0.0, 1.5, shape=n_h - 1)
        beta_full = pm.Deterministic(
            "beta_full", pm.math.concatenate([[0.0], beta]))
        eta = alpha[p_idx] + beta_full[h_idx]
        if n_s > 1:
            gamma = pm.Normal("gamma", 0.0, 1.5, shape=n_s - 1)
            gamma_full = pm.Deterministic(
                "gamma_full", pm.math.concatenate([[0.0], gamma]))
            eta = eta + gamma_full[s_idx]
        pm.Binomial("obs", n=frame["n_screened"].to_numpy(),
                    p=pm.math.sigmoid(eta),
                    observed=frame["n_positive"].to_numpy())
        # Longer and tighter than the Shandong fit. Hantavirus and HEV-C were
        # detected in the settlement arm and nowhere else, which puts the
        # habitat term close to separation and makes the posterior awkward to
        # sample: at 1,000 draws and target_accept 0.9 the primary fit came
        # back with R-hat 1.02 and a tail ESS of 69, failing the project's own
        # gates. These settings are the attempt to clear them honestly; the
        # convergence block records whether they did.
        idata = pm.sample(draws=4000, tune=3000, chains=4, cores=1,
                          target_accept=0.97, random_seed=seed,
                          progressbar=False)

    post = idata.posterior
    a = post["alpha"].values.reshape(-1, n_p)
    b = post["beta_full"].values.reshape(-1, n_h)
    if n_s > 1:
        g = post["gamma_full"].values.reshape(-1, n_s)
    else:
        g = np.zeros((a.shape[0], 1))

    def standardized(level: str) -> np.ndarray:
        """g-computation: every pathogen in every season evaluated as if in
        this habitat, averaged over the panel, as the library model does."""
        j = levels.index(level)
        acc = np.zeros(a.shape[0])
        for k in range(g.shape[1]):
            eta = a + b[:, [j]] + g[:, [k]]
            acc += (1.0 / (1.0 + np.exp(-eta))).mean(axis=1)
        return acc / g.shape[1]

    var_names = ["beta", "mu", "sigma"] + (["gamma"] if n_s > 1 else [])
    summ = az.summary(idata, var_names=var_names)
    conv = {
        "max_rhat": float(summ["r_hat"].max()),
        "min_ess_bulk": float(summ["ess_bulk"].min()),
        "min_ess_tail": float(summ["ess_tail"].min()),
    }
    conv["passes"] = bool(conv["max_rhat"] <= 1.01
                          and conv["min_ess_bulk"] >= 400
                          and conv["min_ess_tail"] >= 400)

    if EXPOSED not in levels or REF not in levels:
        raise ValueError(f"both poles must be present; got {levels}")
    p_exp, p_ref = standardized(EXPOSED), standardized(REF)
    diff = p_exp - p_ref
    lo, hi = az.hdi(diff, hdi_prob=0.95)
    return {
        "contrast": {"exposed": EXPOSED, "reference": REF},
        "standardized_exposed": float(p_exp.mean()),
        "standardized_reference": float(p_ref.mean()),
        "difference_mean": float(diff.mean()),
        "hdi_95_low": float(lo), "hdi_95_high": float(hi),
        "p_direction": float(max((diff > 0).mean(), (diff < 0).mean())),
        "convergence": conv,
        "n_cells": len(frame),
        "n_animal_screenings": int(frame["n_screened"].sum()),
        "n_unassessable_dropped": 0,
        "draws": {"exposed": p_exp, "reference": p_ref, "difference": diff},
        "levels": levels,
        "beta": b,
        "pathogens": list(path.categories),
        "seasons": seasons,
    }


def variants(frame: pd.DataFrame) -> list[tuple[str, pd.DataFrame]]:
    """Each variant is a restriction a sceptical reader would ask for."""
    binary = frame.copy()
    binary["habitat"] = binary["habitat"].replace({"intermediate": EXPOSED})
    return [
        ("all pathogens (primary)", frame),
        ("drop hantavirus", frame[frame.pathogen != "hantavirus"]),
        # The pathogen-level analogue of gate G5. Hantavirus and HEV-C were
        # detected in the settlement arm and in neither other arm, so they
        # can only contribute a between-pathogen difference to a habitat
        # contrast. Arenavirus is the one pathogen present at both poles,
        # and this variant is the contrast restricted to it.
        ("both-pole pathogens only (arenavirus)",
         frame[frame.pathogen == "arenavirus"]),
        ("rainy season only", frame[frame.season == "rainy"]),
        ("dry season only", frame[frame.season == "dry"]),
        ("semi-urban counted as settlement", binary),
    ]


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

    rows = []
    for name, sub in variants(frame):
        r = fit(sub, seed=SEED)
        rows.append({
            "variant": name, "n_cells": len(sub),
            "difference": r["difference_mean"],
            "low": r["hdi_95_low"], "high": r["hdi_95_high"],
            "p_direction": r["p_direction"],
            "converged": r["convergence"]["passes"],
            "crosses_zero": bool(r["hdi_95_low"] <= 0.0 <= r["hdi_95_high"]),
        })
        print(f"  {name:36} {r['difference_mean']:+.4f} "
              f"[{r['hdi_95_low']:+.4f}, {r['hdi_95_high']:+.4f}]")
    pd.DataFrame(rows).to_parquet(OUT / "analysis" / "sensitivity.parquet",
                                  index=False)
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
