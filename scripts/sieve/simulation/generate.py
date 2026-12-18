"""Generate a synthetic deposit from stated parameters.

The generator is the model, run forwards. Every quantity the analysis later
estimates is set here by hand, so a fit can be compared against the number
that produced the data rather than against another fit.

Two groups of parameters are kept apart deliberately, because they answer
different questions:

* **Design parameters** describe what a depositor controls -- how many
  libraries, split how between arms, over how many host species, how many of
  which are sampled on both sides, at what depth, and what fraction of the
  library x lineage grid was actually screened. These are the quantities a
  recommendation can be written about.
* **Generative parameters** describe what nature supplies -- the baseline
  detection rate, the habitat effect, and how much lineages, hosts, sites and
  batches vary. These are assumptions, not recommendations, and results are
  reported across a range of them rather than at one favoured value.

The response is three-state, as everywhere else in this project. A cell that
is not screened is returned as ``NA`` and must be dropped before a design is
built; it is never a zero.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

import numpy as np
import pandas as pd


def _expit(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-x))


@dataclass
class SimulationParameters:
    """Everything needed to produce one synthetic deposit."""

    # ---- design: what a depositor controls -----------------------------
    n_libraries: int = 206
    frac_exposed: float = 0.5
    n_lineages: int = 49
    n_hosts: int = 18
    host_overlap: float = 0.6
    n_sites: int = 12
    n_batches: int = 4
    screening_completeness: float = 1.0
    missingness: str = "mcar"          # mcar | depth_dependent
    depth_median_exposed: float = 18e6
    depth_median_unexposed: float = 20e6
    depth_log_sd: float = 0.45
    depth_floor: float = 1e6

    # ---- generative: what nature supplies ------------------------------
    mu: float = -4.85
    beta_U: float = 0.35
    gamma_depth: float = 0.15
    sigma_lineage: float = 1.10
    sigma_host: float = 0.55
    sigma_site: float = 0.30
    sigma_batch: float = 0.20

    seed: int = 20250101

    def validate(self) -> None:
        if not 0.0 < self.frac_exposed < 1.0:
            raise ValueError("frac_exposed must lie strictly between 0 and 1")
        if not 0.0 <= self.host_overlap <= 1.0:
            raise ValueError("host_overlap must lie in [0, 1]")
        if not 0.0 < self.screening_completeness <= 1.0:
            raise ValueError("screening_completeness must lie in (0, 1]")
        if self.missingness not in {"mcar", "depth_dependent"}:
            raise ValueError(f"unknown missingness mechanism: {self.missingness}")
        if min(self.n_libraries, self.n_lineages, self.n_hosts) < 2:
            raise ValueError("need at least two libraries, lineages and hosts")
        if self.n_hosts < 2:
            raise ValueError("a host overlap fraction is undefined for one host")

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _assign_hosts(rng, p: SimulationParameters, U: np.ndarray) -> np.ndarray:
    """Assign host species so that a stated fraction of libraries is in a host
    sampled on BOTH sides of the contrast.

    This is the quantity gate G5 measures. It is set here directly rather than
    emerging from the draw, so a sweep over it means what it says.
    """
    n_shared = max(1, round(p.n_hosts * 0.5))
    shared = np.arange(n_shared)
    exclusive_exposed = np.arange(n_shared, n_shared + (p.n_hosts - n_shared) // 2)
    exclusive_unexposed = np.arange(n_shared + len(exclusive_exposed), p.n_hosts)
    if len(exclusive_exposed) == 0:
        exclusive_exposed = shared[:1]
    if len(exclusive_unexposed) == 0:
        exclusive_unexposed = shared[:1]

    host = np.empty(len(U), dtype=int)
    in_shared = rng.random(len(U)) < p.host_overlap
    host[in_shared] = rng.choice(shared, size=int(in_shared.sum()))
    rest = ~in_shared
    exposed_rest = rest & (U == 1)
    unexposed_rest = rest & (U == 0)
    host[exposed_rest] = rng.choice(exclusive_exposed, size=int(exposed_rest.sum()))
    host[unexposed_rest] = rng.choice(exclusive_unexposed, size=int(unexposed_rest.sum()))
    return host


def generate_deposit(p: SimulationParameters) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Return (analysis frame, ground truth).

    The frame carries the same columns a real deposit's analysis frame does, so
    it can be handed to the production design builder unchanged. ``y`` is NaN
    for an unscreened cell.
    """
    p.validate()
    rng = np.random.default_rng(p.seed)

    n_exposed = round(p.n_libraries * p.frac_exposed)
    U_lib = np.concatenate([np.ones(n_exposed), np.zeros(p.n_libraries - n_exposed)])
    rng.shuffle(U_lib)

    host_lib = _assign_hosts(rng, p, U_lib)
    site_lib = rng.integers(0, p.n_sites, size=p.n_libraries)
    batch_lib = rng.integers(0, p.n_batches, size=p.n_libraries)

    median = np.where(U_lib == 1, p.depth_median_exposed, p.depth_median_unexposed)
    depth_lib = np.exp(np.log(median) + rng.normal(0.0, p.depth_log_sd, p.n_libraries))
    depth_lib = np.maximum(depth_lib, p.depth_floor)

    a_lineage = rng.normal(0.0, p.sigma_lineage, p.n_lineages)
    a_host = rng.normal(0.0, p.sigma_host, p.n_hosts)
    a_site = rng.normal(0.0, p.sigma_site, p.n_sites)
    a_batch = rng.normal(0.0, p.sigma_batch, p.n_batches)

    lib_ix = np.repeat(np.arange(p.n_libraries), p.n_lineages)
    lin_ix = np.tile(np.arange(p.n_lineages), p.n_libraries)

    log_depth = np.log(depth_lib)
    log_depth_z = (log_depth - log_depth.mean()) / (log_depth.std() or 1.0)

    eta = (
        p.mu
        + p.beta_U * U_lib[lib_ix]
        + p.gamma_depth * log_depth_z[lib_ix]
        + a_lineage[lin_ix]
        + a_host[host_lib[lib_ix]]
        + a_site[site_lib[lib_ix]]
        + a_batch[batch_lib[lib_ix]]
    )
    prob = _expit(eta)
    y = rng.binomial(1, prob).astype(float)

    # ---- the third state -------------------------------------------------
    if p.screening_completeness < 1.0:
        if p.missingness == "mcar":
            screened = rng.random(len(y)) < p.screening_completeness
        else:
            # Shallower libraries are screened for less. Calibrated so that the
            # overall screened fraction still matches the stated completeness.
            s = log_depth_z[lib_ix]
            lp = (s - s.mean()) / (s.std() or 1.0)
            offset = np.log(p.screening_completeness / (1 - p.screening_completeness))
            screened = rng.random(len(y)) < _expit(offset + 1.2 * lp)
        y[~screened] = np.nan

    frame = pd.DataFrame(
        {
            "library_id": [f"SYN-{i:05d}" for i in lib_ix],
            "virus_unit": [f"synthetic_lineage_{j:04d}" for j in lin_ix],
            "virus_family": [f"synthetic_family_{j % 8:02d}" for j in lin_ix],
            "y": y,
            "habitat": np.where(U_lib[lib_ix] == 1, "settlement", "wild"),
            "U": U_lib[lib_ix],
            "host_species": [f"Synthetic_host_{h:03d}" for h in host_lib[lib_ix]],
            "host_id": [f"SYN-{i:05d}" for i in lib_ix],
            "tissue_group": "synthetic_tissue",
            "site_id": [f"synthetic_site_{s:03d}" for s in site_lib[lib_ix]],
            "sequencing_batch": [f"synthetic_batch_{b:02d}" for b in batch_lib[lib_ix]],
            "effective_depth": depth_lib[lib_ix],
            "log_depth_z": log_depth_z[lib_ix],
            "log_pool_size_z": 0.0,
            "time_z": 0.0,
            "synthetic": True,
        }
    )

    truth = {
        "synthetic": True,
        "parameters": p.to_dict(),
        "beta_U_logit": p.beta_U,
        "contrast_probability_difference": true_contrast(p, a_lineage, a_host,
                                                         a_site, a_batch, log_depth_z),
        "n_cells": len(y),
        "n_unassessable": int(np.isnan(y).sum()),
        "observed_detection_rate": float(np.nanmean(y)),
        "host_overlap_realized": _realized_overlap(frame),
    }
    return frame, truth


def _realized_overlap(frame: pd.DataFrame) -> float:
    """Fraction of libraries whose host species appears in both arms."""
    lib = frame.drop_duplicates("library_id")[["library_id", "host_species", "U"]]
    poles = lib.groupby("host_species")["U"].nunique()
    shared = set(poles[poles > 1].index)
    return float(lib["host_species"].isin(shared).mean())


def true_contrast(
    p: SimulationParameters,
    a_lineage: np.ndarray,
    a_host: np.ndarray,
    a_site: np.ndarray,
    a_batch: np.ndarray,
    log_depth_z: np.ndarray,
) -> float:
    """The estimand, computed from the parameters that generated the data.

    This is the same g-computation the analysis performs: average the implied
    probability over the reference population under each arm, holding
    everything else at its realised value, and difference. It is NOT
    ``expit(mu + beta)`` minus ``expit(mu)``, which would ignore the
    random-effect distribution and so would not be the quantity estimated.
    """
    grid_lineage = np.repeat(a_lineage, len(a_host))
    grid_host = np.tile(a_host, len(a_lineage))
    base = p.mu + grid_lineage + grid_host + a_site.mean() + a_batch.mean()
    base = base + p.gamma_depth * float(np.mean(log_depth_z))
    return float(np.mean(_expit(base + p.beta_U)) - np.mean(_expit(base)))
