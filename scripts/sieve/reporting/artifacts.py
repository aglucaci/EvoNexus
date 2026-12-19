"""Resolve analysis artifacts and report honestly on what is missing.

Nothing in the reporting layer invents a value. If an artifact is absent, the
figure is emitted as a labelled placeholder, the table is omitted with a
reason, and the legend says "not generated" instead of a sample size.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from sieve.core.io import read_json, read_table, resolve_table


@dataclass
class ArtifactStore:
    """Lazy, forgiving access to the results tree."""

    root: Path
    missing: list[str] = field(default_factory=list)
    _cache: dict[str, Any] = field(default_factory=dict, repr=False)

    def __post_init__(self) -> None:
        self.root = Path(self.root)

    # -- low-level -------------------------------------------------------
    def path(self, *parts: str) -> Path:
        return self.root.joinpath(*parts)

    def table(self, *parts: str) -> pd.DataFrame | None:
        key = "table:" + "/".join(parts)
        if key in self._cache:
            return self._cache[key]
        try:
            df = read_table(self.path(*parts))
        except (FileNotFoundError, OSError):
            self.missing.append("/".join(parts))
            df = None
        self._cache[key] = df
        return df

    def json(self, *parts: str) -> dict[str, Any] | None:
        key = "json:" + "/".join(parts)
        if key in self._cache:
            return self._cache[key]
        p = self.path(*parts)
        if not p.exists():
            self.missing.append("/".join(parts))
            doc = None
        else:
            try:
                doc = read_json(p)
            except Exception:
                self.missing.append("/".join(parts))
                doc = None
        self._cache[key] = doc
        return doc

    def exists(self, *parts: str) -> bool:
        p = self.path(*parts)
        if p.exists():
            return True
        try:
            resolve_table(p)
            return True
        except FileNotFoundError:
            return False

    # -- named artifacts --------------------------------------------------
    def canonical(self, name: str) -> pd.DataFrame | None:
        return self.table("processed", name)

    def qc(self) -> dict[str, Any] | None:
        return self.json("qc", "qc_gates.json")

    def waterfall(self) -> pd.DataFrame | None:
        return self.table("qc", "exclusion_waterfall")

    def analysis_frame(self, resolution: str = "lineage") -> pd.DataFrame | None:
        return self.table("matrix", f"analysis_frame_{resolution}")

    def matrix_metadata(self, resolution: str = "lineage") -> dict[str, Any] | None:
        return self.json("matrix", f"matrix_metadata_{resolution}.json")

    def contrast(self) -> pd.DataFrame | None:
        return self.table("bayesian", "habitat_contrast")

    def contrast_by_family(self) -> pd.DataFrame | None:
        return self.table("bayesian", "habitat_contrast_by_family")

    def contrast_draws(self) -> pd.DataFrame | None:
        return self.table("bayesian", "habitat_contrast_draws")

    def contrast_metadata(self) -> dict[str, Any] | None:
        return self.json("bayesian", "habitat_contrast_metadata.json")

    def contrast_levels(self) -> tuple[str, str]:
        """The habitat pole names this run actually compared.

        The figures hard-coded ``settlement``/``wild``, so a run of any other
        pair was drawn with the default names on its axes and, worse, its
        reference libraries were filtered out by name and silently vanished
        from the panels that select on habitat.
        """
        for source, keys in (
            (self.contrast_metadata(), ("exposed", "reference")),
            ((self.matrix_metadata() or {}).get("contrast"), ("exposed", "reference")),
            ((self.qc() or {}).get("habitat_contrast"), ("exposed", "reference")),
        ):
            if isinstance(source, dict):
                exposed, reference = source.get(keys[0]), source.get(keys[1])
                if exposed and reference and exposed != reference:
                    return str(exposed), str(reference)
        return "settlement", "wild"

    def raw_rates(self) -> pd.DataFrame | None:
        return self.table("bayesian", "raw_detection_rates")

    def sensitivity(self) -> pd.DataFrame | None:
        return self.table("bayesian", "sensitivity")

    def draw_sensitivity(self) -> pd.DataFrame | None:
        """The contrast refitted over a grid of chain lengths and seeds.

        Absent for most deposits: it is written only by
        ``scripts/draw_sensitivity.py``, which is run when a result's
        dependence on sampler settings is itself in question.
        """
        return self.table("bayesian", "draw_sensitivity")

    def model_comparison(self) -> pd.DataFrame | None:
        return self.table("bayesian", "model_comparison")

    def bayesian_status(self) -> dict[str, Any] | None:
        return self.json("bayesian", "bayesian_status.json")

    def prior_check(self) -> dict[str, Any] | None:
        return self.json("bayesian", "prior_predictive_check.json")

    def posterior_predictive(self) -> dict[str, Any] | None:
        return self.json("bayesian", "posterior_predictive_check.json")

    def parameter_recovery(self) -> pd.DataFrame | None:
        return self.table("bayesian", "parameter_recovery")

    def convergence(self, model: str) -> dict[str, Any] | None:
        return self.json("bayesian", f"convergence_{model}.json")

    def posterior_summary(self, model: str) -> pd.DataFrame | None:
        return self.table("bayesian", f"posterior_summary_{model}")

    def connectivity(self) -> pd.DataFrame | None:
        return self.table("connectivity", "connectivity")

    def connectivity_metadata(self) -> dict[str, Any] | None:
        return self.json("connectivity", "connectivity_metadata.json")

    def connectivity_permutation(self) -> pd.DataFrame | None:
        return self.table("connectivity", "connectivity_permutation_null")

    def selection_results(self) -> pd.DataFrame | None:
        return self.table("evolution", "selection_results")

    def evolution_status(self) -> dict[str, Any] | None:
        return self.json("evolution", "evolution_status.json")

    def lineage_results(self) -> pd.DataFrame | None:
        return self.table("evolution", "evolution_lineage_results")

    def a3_audit(self) -> pd.DataFrame | None:
        return self.table("evolution", "a3_audit")

    def a3_verdict(self) -> dict[str, Any] | None:
        """The prespecified Path A / Path B verdict, for legends and tables."""
        verdict = self.json("evolution", "a3_audit.json")
        if verdict is None:
            status = self.evolution_status() or {}
            verdict = status.get("a3_audit")
        return verdict

    def cv_folds(self) -> pd.DataFrame | None:
        return self.table("validation", "cv_folds")

    def calibration(self, group: str = "site_id") -> pd.DataFrame | None:
        return self.table("validation", f"calibration_{group}")

    def validation_metadata(self) -> dict[str, Any] | None:
        return self.json("validation", "validation_metadata.json")

    def manifest(self) -> dict[str, Any] | None:
        return self.json("acquisition", "manifest.json")

    # -- run record -------------------------------------------------------
    def is_synthetic(self) -> bool:
        for doc in (self.bayesian_status(), self.qc(), self.matrix_metadata(),
                    self.manifest()):
            if isinstance(doc, dict) and doc.get("synthetic"):
                return True
        return False

    def availability(self, requirements: dict[str, bool]) -> dict[str, Any]:
        present = {k: v for k, v in requirements.items() if v}
        absent = sorted(k for k, v in requirements.items() if not v)
        return {"available": sorted(present), "missing": absent, "complete": not absent}


@dataclass
class StratumStore(ArtifactStore):
    """A deposit published as habitat strata rather than libraries.

    Sun et al. is a printed table, not a sequencing archive, so it never goes
    through the matrix and Bayesian stages and has no ``bayesian/`` tree. Its
    contrast lives in ``analysis/`` in a shape of its own. Presenting it
    through the same interface is what lets it stand beside the library-level
    deposits in the figures instead of being exiled to a supplement: it is a
    third answer to the paper's question, and the one arm the others lack.

    Every accessor it does not override inherits the base class's behaviour of
    returning ``None`` for an absent artifact, which is exactly right here --
    a panel this deposit cannot populate should skip it, not fabricate it.
    """

    def contrast(self) -> pd.DataFrame | None:
        doc = self.json("analysis", "contrast.json")
        if not doc:
            return None
        return pd.DataFrame([{
            "quantity": "standardized difference",
            "mean": doc["difference_mean"],
            "hdi_95_low": doc["hdi_95_low"],
            "hdi_95_high": doc["hdi_95_high"],
            "p_direction_positive": doc.get("p_direction", float("nan")),
        }])

    def contrast_levels(self) -> tuple[str, str]:
        doc = self.json("analysis", "contrast.json") or {}
        pair = doc.get("contrast") or {}
        exposed, reference = pair.get("exposed"), pair.get("reference")
        if exposed and reference:
            return str(exposed), str(reference)
        return super().contrast_levels()

    def contrast_draws(self) -> pd.DataFrame | None:
        return self.table("analysis", "contrast_draws")

    def sensitivity(self) -> pd.DataFrame | None:
        """Renamed to the column names the library-level sensitivity uses."""
        table = self.table("analysis", "sensitivity")
        if table is None or not len(table):
            return None
        out = table.rename(columns={"difference": "mean_difference",
                                    "low": "hdi_low", "high": "hdi_high"})
        out["dimension"] = "stratum"
        out["status"] = out.get("converged", True).map(
            lambda ok: "ok" if ok else "not_estimable")
        return out

    def convergence(self, model: str) -> dict[str, Any] | None:
        doc = self.json("analysis", "contrast.json") or {}
        conv = doc.get("convergence")
        return dict(conv) if isinstance(conv, dict) else None
