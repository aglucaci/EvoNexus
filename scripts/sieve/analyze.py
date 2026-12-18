"""One command for a whole dataset: deposit in, posterior out.

The four stages — build, qc, matrix, bayesian — were only ever runnable as
four separate invocations, each needing the previous one's output directory
spelled correctly and the same ``--dataset`` repeated three times. That is
four chances to point a stage at the wrong frame, or to run the matrix for
one contrast and the gates for another, and nothing downstream would notice.

``sieve analyze --dataset <id>`` runs them in order under one output root,
with one contrast resolved once and passed to every stage.

**A QC gate failure stops the fit.** That is the pipeline's own rule, not a
new one: ``on_critical_failure.stop_primary_model`` is true, and a wrapper
that quietly fitted anyway would turn a stop into a suggestion. Neither built
deposit currently passes, so this is the normal path, not an edge case. Pass
``--despite-gates`` to fit regardless; the result is labelled, the QC verdict
travels beside it, and nothing about the gate changes.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from sieve.core.config import load_config
from sieve.quantify.matrix import dataset_contrast

#: Which builder each registered dataset uses, and what it needs on disk.
#: A dataset absent here cannot be run by this command even if it has a
#: declared contrast — the contrast says what to compare, not how to read the
#: deposit.
BUILDERS: dict[str, dict[str, str]] = {
    "he2022_game_animals": {
        "builder": "sieve.harmonize.he2022:run_build_he2022",
        "deposit": "data/external/he2022_game_animals",
    },
    "wuhan_shenzhen_megacities": {
        "builder": "sieve.harmonize.xiang2026:run_build_xiang2026",
        "deposit": "data/external/wuhan_shenzhen_megacities",
    },
    "xin2025_guangdong": {
        "builder": "sieve.harmonize.xin2025:run_build_xin2025",
        "deposit": "data/external/xin2025_guangdong",
    },
}


class AnalyzeError(RuntimeError):
    """Raised when the run cannot start, or a stage refuses."""


def _load_builder(spec: str):
    module_name, _, attribute = spec.partition(":")
    module = __import__(module_name, fromlist=[attribute])
    return getattr(module, attribute)


def run_analysis(
    dataset: str,
    out_dir: str | Path | None = None,
    deposit_dir: str | Path | None = None,
    models: list[str] | None = None,
    resolution: str = "lineage",
    draws: int | None = None,
    tune: int | None = None,
    chains: int | None = None,
    cores: int | None = None,
    seed: int | None = None,
    engine: str = "auto",
    despite_gates: bool = False,
    report: bool = False,
    filters_config: str = "viral_filters",
) -> dict[str, Any]:
    """Build, gate, frame and fit one dataset under a single output root."""
    entry = BUILDERS.get(dataset)
    if entry is None:
        raise AnalyzeError(
            f"no builder is registered for dataset '{dataset}'. Registered: "
            + ", ".join(sorted(BUILDERS))
        )

    # Resolve the contrast before anything runs: an undeclared dataset should
    # fail in the first second, not after a build.
    filters = load_config(filters_config)
    exposed, reference, rationale = dataset_contrast(filters, dataset)

    deposit = Path(deposit_dir or entry["deposit"])
    if not deposit.is_dir():
        raise AnalyzeError(
            f"no deposit at {deposit}. Fetch it first:\n"
            f"  sieve fetch --only {dataset}"
        )

    root = Path(out_dir or Path("results") / dataset)
    root.mkdir(parents=True, exist_ok=True)

    stages: list[dict[str, Any]] = []

    # 1. Build ---------------------------------------------------------------
    build = _load_builder(entry["builder"])
    built = build(deposit, root / "processed")
    counts = (built.get("summary") or {}).get("counts") or {}
    stages.append({"stage": "build", "status": "ok",
                   "libraries": counts.get("libraries"),
                   "out": str(root / "processed")})

    # 2. QC ------------------------------------------------------------------
    from sieve.qc.run import run_qc

    qc = run_qc(processed_dir=root / "processed", out_dir=root / "qc",
                dataset=dataset, filters_config=filters_config)
    stages.append({"stage": "qc", "status": qc["status"],
                   "primary_model_allowed": qc["primary_model_allowed"],
                   "out": str(root / "qc")})

    # 3. Matrix --------------------------------------------------------------
    from sieve.quantify.matrix import run_matrix

    matrix = run_matrix(processed_dir=root / "processed", out_dir=root / "matrix",
                        resolution=resolution, dataset=dataset,
                        filters_config=filters_config)
    stages.append({"stage": "matrix", "status": matrix.get("status", "ok"),
                   "out": str(root / "matrix")})

    frame_path = Path(root / "matrix" / f"analysis_frame_{resolution}.parquet")

    # 4. Bayesian ------------------------------------------------------------
    # The gate decides, unless the caller says otherwise in as many words.
    if not qc["primary_model_allowed"] and not despite_gates:
        stages.append({
            "stage": "bayesian",
            "status": "skipped",
            "reason": "a critical QC gate failed; the primary model is not "
                      "run. Re-run with --despite-gates to fit anyway, and "
                      f"read {root / 'qc' / 'qc_report.md'} first.",
        })
        return _summary(dataset, exposed, reference, rationale, root, stages,
                        qc, matrix, fitted=False)

    from sieve.bayesian.run import run_bayesian

    fit = run_bayesian(
        frame_path=frame_path, out_dir=root / "bayesian",
        models=models, engine=engine, draws=draws, tune=tune,
        chains=chains, cores=cores, seed=seed,
        processed_dir=root / "processed",
    )
    stages.append({"stage": "bayesian", "status": fit.get("status", "ok"),
                   "engine": fit.get("engine"), "out": str(root / "bayesian"),
                   "gates_passed": qc["primary_model_allowed"]})

    if report:
        _downstream(root, frame_path, cores, stages,
                    model=(models or ["M3"])[-1])

    return _summary(dataset, exposed, reference, rationale, root, stages,
                    qc, matrix, fitted=True)


def _downstream(root: Path, frame_path: Path, cores: int | None,
                stages: list[dict[str, Any]], model: str = "M3") -> None:
    """Connectivity, cross-validation and the figures.

    Figures 3 and 5 are drawn from connectivity and cross-validation
    respectively, and neither runs as part of a fit — so a plain `analyze`
    produced no figures at all, and the two that depend on these stages were
    emitted as "not generated" placeholders that read like a limitation of
    the data rather than a step nobody had run.

    The directory is `validation`, not `validate`: that is where the report's
    ArtifactStore looks, and a mismatch here silently costs Figure 5.
    """
    from sieve.connectivity.compute import run_connectivity
    from sieve.reporting.run import run_reporting
    from sieve.validation.crossval import run_validation

    for name, call, out in (
        ("connectivity", lambda: run_connectivity(
            posterior_dir=root / "bayesian", model=model,
            frame_path=frame_path, out_dir=root / "connectivity"),
         root / "connectivity"),
        ("validation", lambda: run_validation(
            frame_path=frame_path, out_dir=root / "validation",
            cores=cores), root / "validation"),
        ("report", lambda: run_reporting(
            results_dir=root, out_dir=root / "report"), root / "report"),
    ):
        try:
            result = call()
            stages.append({"stage": name,
                           "status": (result or {}).get("status", "ok"),
                           "out": str(out)})
        except Exception as exc:  # a later stage should still be attempted
            stages.append({"stage": name, "status": "failed",
                           "reason": f"{type(exc).__name__}: {exc}"})


def _summary(dataset, exposed, reference, rationale, root, stages, qc, matrix,
             fitted: bool) -> dict[str, Any]:
    return {
        "dataset": dataset,
        "contrast": f"{exposed} vs {reference}",
        "rationale": rationale,
        "out_dir": str(root),
        "primary_model_allowed": qc["primary_model_allowed"],
        "fitted": fitted,
        "frame": matrix.get("frame"),
        "stages": stages,
        "status": "ok" if qc["primary_model_allowed"] else "gate_failure",
    }


def report_lines(result: dict[str, Any]) -> list[str]:
    """What happened, in the order it happened."""
    lines = [
        f"dataset:  {result['dataset']}",
        f"contrast: {result['contrast']}",
        f"out:      {result['out_dir']}",
        "",
    ]
    for stage in result["stages"]:
        line = f"  {stage['stage']:9s} {stage['status']}"
        if stage.get("libraries") is not None:
            line += f"  ({stage['libraries']} libraries)"
        if stage.get("engine"):
            line += f"  ({stage['engine']})"
        lines.append(line)
        if stage.get("reason"):
            lines.append(f"            {stage['reason']}")
    lines.append("")
    if not result["primary_model_allowed"]:
        lines.append(
            "QC STOP -- this run succeeded. A critical gate measured the "
            "deposit and it did not clear the threshold, so the primary model "
            "was not fitted. That is a finding about the data, not a failure "
            "of the pipeline."
        )
        if not result["fitted"]:
            lines.append("To fit anyway: re-run with --despite-gates --cores 1.")
        else:
            lines.append("Fitted under --despite-gates: any posterior here "
                         "describes the data; it is not a released estimate.")
    return lines
