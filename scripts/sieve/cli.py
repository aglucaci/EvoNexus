"""Command-line interface. Every Nextflow process calls one of these."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

from sieve.core import console


def _print(result: Any) -> None:
    """The command's result: JSON, on stdout, alone.

    Banner, progress and warnings all go to stderr, so `sieve ... | jq` gets
    a clean payload and no amount of ornament can corrupt it.
    """
    console.result(result)


# ---------------------------------------------------------------------------
# subcommands
# ---------------------------------------------------------------------------
def cmd_simulate(args: argparse.Namespace) -> int:
    from sieve.simulate import simulate

    out = simulate(args.out_dir, n_sites=args.sites, n_libraries=args.libraries,
                   n_viruses=args.viruses, seed=args.seed)
    _print({"status": "ok", "paths": out["paths"],
            "dimensions": out["truth"]["dimensions"]})
    return 0


def cmd_acquire(args: argparse.Namespace) -> int:
    from sieve.acquire.run import run_acquire

    _print(run_acquire(
        out_dir=args.out_dir, mode=args.mode, offline=args.offline,
        synthetic=args.synthetic, synthetic_seed=args.seed,
        synthetic_libraries=args.libraries, synthetic_viruses=args.viruses,
    ))
    return 0


def cmd_inventory(args: argparse.Namespace) -> int:
    from sieve.acquire.inventory import inventory_directory, write_inventory

    inv = inventory_directory(args.raw_dir)
    paths = write_inventory(inv, args.out_dir)
    _print({"status": "ok", "n_files": inv["n_files"],
            "expectations": inv["expectations"],
            "paths": {k: str(v) for k, v in paths.items()}})
    return 0


def cmd_harmonize(args: argparse.Namespace) -> int:
    from sieve.harmonize.mapping import MappingError
    from sieve.harmonize.run import run_harmonize

    try:
        _print(run_harmonize(
            inventory_path=args.inventory, raw_dir=args.raw_dir, out_dir=args.out_dir,
            overrides=args.overrides, allow_role_guess=args.allow_role_guess,
            require_approval=not args.skip_approval, synthetic=args.synthetic,
        ))
    except MappingError as exc:
        print(str(exc), file=sys.stderr)
        return 2
    return 0


def cmd_qc(args: argparse.Namespace) -> int:
    from sieve.qc.run import run_qc

    _print(run_qc(processed_dir=args.processed_dir, out_dir=args.out_dir,
                  synthetic=args.synthetic, fail_on_critical=args.fail_on_critical,
                  dataset=args.dataset))
    return 0


def cmd_matrix(args: argparse.Namespace) -> int:
    from sieve.quantify.matrix import run_matrix

    _print(run_matrix(processed_dir=args.processed_dir, out_dir=args.out_dir,
                      resolution=args.resolution, synthetic=args.synthetic,
                      dataset=args.dataset))
    return 0


def cmd_bayesian(args: argparse.Namespace) -> int:
    from sieve.bayesian.run import run_bayesian

    _print(run_bayesian(
        frame_path=args.frame, out_dir=args.out_dir, models=args.models,
        prior_variant=args.prior_variant, engine=args.engine, draws=args.draws,
        tune=args.tune, chains=args.chains, cores=args.cores, seed=args.seed,
        host_covariance_path=args.host_covariance, truth_path=args.truth,
        synthetic=args.synthetic, run_sensitivity=not args.no_sensitivity,
        skip_primary=args.skip_primary, processed_dir=args.processed_dir,
    ))
    return 0


def cmd_connectivity(args: argparse.Namespace) -> int:
    from sieve.connectivity.compute import run_connectivity

    _print(run_connectivity(
        posterior_dir=args.posterior_dir, model=args.model, frame_path=args.frame,
        out_dir=args.out_dir, n_permutations=args.permutations, seed=args.seed,
        host_distance_path=args.host_covariance, synthetic=args.synthetic,
    ))
    return 0


def cmd_evolution(args: argparse.Namespace) -> int:
    from sieve.evolution.pipeline import run_evolution

    _print(run_evolution(
        processed_dir=args.processed_dir, sequences_path=args.sequences,
        out_dir=args.out_dir, host_newick=args.host_newick,
        connectivity_path=args.connectivity, synthetic=args.synthetic,
    ))
    return 0


def cmd_design(args: argparse.Namespace) -> int:
    """Design analysis on synthetic deposits. Never an estimate of a real effect."""
    from sieve.core.config import config_dir, load_config
    from sieve.simulation import StudySettings, run_study

    priors_cfg = load_config("priors")
    priors = priors_cfg["variants"][priors_cfg["default"]]
    settings = StudySettings(replicates=args.replicates, draws=args.draws,
                             tune=args.tune, chains=args.chains)
    _print(run_study(
        study=args.study, out_dir=args.out_dir,
        simulation_config=config_dir() / "simulation.yaml", priors=priors,
        settings=settings, overwrite=args.overwrite,
        progress=console.step,
    ))
    return 0


def cmd_validate(args: argparse.Namespace) -> int:
    from sieve.validation.crossval import run_validation

    _print(run_validation(
        frame_path=args.frame, out_dir=args.out_dir, posterior_dir=args.posterior_dir,
        model=args.model, group_columns=args.group_columns, n_folds=args.folds,
        engine=args.engine, draws=args.draws, tune=args.tune, chains=args.chains,
        cores=args.cores, synthetic=args.synthetic,
    ))
    return 0


def cmd_report(args: argparse.Namespace) -> int:
    from sieve.reporting.run import run_reporting

    _print(run_reporting(results_dir=args.results_dir, out_dir=args.out_dir,
                         compare_dir=args.compare))
    return 0


def cmd_schema(args: argparse.Namespace) -> int:
    from sieve.core.schema import schema_as_dict

    schema = schema_as_dict()
    if args.markdown:
        lines = ["# Data dictionary", "",
                 "Generated from `sieve.core.schema`. Do not edit by hand.", ""]
        for name, spec in schema.items():
            lines += [
                f"## `{name}.parquet`", "",
                f"- Unit of observation: {spec['unit']}",
                f"- Primary key: {', '.join('`' + k + '`' for k in spec['primary_key'])}",
            ]
            if spec["foreign_keys"]:
                lines.append("- Foreign keys: " + ", ".join(
                    f"`{k}` → `{v}`" for k, v in spec["foreign_keys"].items()))
            lines += ["", "| Column | Type | Required | Nullable | Allowed values | Description |",
                      "| --- | --- | --- | --- | --- | --- |"]
            for col in spec["columns"]:
                allowed = ", ".join(f"`{a}`" for a in col["allowed"]) if col["allowed"] else "—"
                lines.append(
                    f"| `{col['name']}` | {col['dtype']} | "
                    f"{'yes' if col['required'] else 'no'} | "
                    f"{'yes' if col['nullable'] else 'no'} | {allowed} | "
                    f"{col['description'] or '—'} |"
                )
            lines.append("")
        Path(args.markdown).parent.mkdir(parents=True, exist_ok=True)
        Path(args.markdown).write_text("\n".join(lines), encoding="utf-8")
        _print({"status": "ok", "written": args.markdown})
    else:
        _print(schema)
    return 0


def cmd_screen(args) -> int:
    """Screen candidate dataset files for the three-state detection requirement."""
    import json as _json

    from sieve.acquire.screen import screen_path, screen_report_markdown

    results: list = []
    for target in args.paths:
        results.extend(screen_path(target, sheet=args.sheet))
    if not results:
        print("[sieve] nothing to screen")
        return 1

    for r in results:
        zf = "n/a" if r.zero_fraction is None else f"{r.zero_fraction:.1%}"
        name = r.path.split("/")[-1]
        print(f"  {r.verdict:<13} {r.layout:<16} {r.n_rows:>6}x{r.n_cols:<6} "
              f"zeros={zf:<8} {name}")

    if args.out:
        out = Path(args.out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "screening.md").write_text(screen_report_markdown(results), encoding="utf-8")
        (out / "screening.json").write_text(
            _json.dumps([r.to_dict() for r in results], indent=2), encoding="utf-8"
        )
        print(f"[sieve] wrote {out / 'screening.md'}")

    # A non-zero exit when nothing is usable, so the command can gate a script.
    return 0 if any(r.verdict == "suitable" for r in results) else 2


def cmd_build_xin(args) -> int:
    """Build canonical tables from the Xin et al. 2025 Guangdong deposit."""
    from sieve.harmonize.xin2025 import DepositError, run_build_xin2025

    try:
        result = run_build_xin2025(args.deposit_dir, args.out)
    except DepositError as exc:
        print(f"[sieve] {exc}")
        return 1

    s = result["summary"]
    print(f"  {s['libraries_total']} libraries x {s['pathogens']} pathogens "
          f"= {s['cells_total']} cells")
    print(f"  assessable: {s['cells_assessable']} "
          f"({s['cells_positive']} positive, {s['cells_negative']} negative)")
    print(f"  unassessable: {s['cells_unassessable']} cells from "
          f"{s['libraries_unassessable']} libraries absent from the published matrix")
    print("  habitat: none published; every site is 'unknown', so this deposit "
          "cannot enter the primary contrast")
    print(f"[sieve] wrote {args.out}")
    return 0 if result["status"] == "ok" else 2


def cmd_build_he(args) -> int:
    """Build canonical tables from the He et al. 2022 game-animal deposit."""
    from sieve.harmonize.he2022 import DepositError, run_build_he2022

    try:
        result = run_build_he2022(args.deposit_dir, args.out,
                                  zoo_habitat=args.zoo_habitat)
    except DepositError as exc:
        print(f"[sieve] {exc}")
        return 1

    summary = result["summary"]
    counts, habitat = summary["counts"], summary["habitat"]
    print(f"  {counts['libraries']} libraries x {counts['viruses']} lineages "
          f"= {counts['detections_cells']} cells "
          f"({counts['detections_positive']} positive, "
          f"{counts['zero_fraction']:.2%} zero)")
    print(f"  {counts['animals']:.0f} animals in {counts['libraries']} pools, "
          f"{counts['host_species']} species; "
          f"{counts['pool_size_missing']} libraries have no pool size")
    print("  habitat: " + ", ".join(f"{k} {v}" for k, v in habitat["counts"].items())
          + f" (Living condition; zoos -> {habitat['zoo_habitat']})")

    floor = summary["abundance_floor"]
    print(f"  floor: RPM >= {floor['rpm']:g}, stated on the sheet; "
          "a zero is below the floor in a screened library")
    selection = summary["selection_on_outcome"]
    print(f"  {selection['all_zero_libraries']} all-zero libraries, "
          f"{selection['all_zero_viruses']} all-zero lineages "
          f"-> {selection['verdict']}")

    contrast = summary["contrast"]
    for pair, detail in contrast["pairs"].items():
        print(f"    {pair}: {detail['libraries_total']} libraries, "
              f"{detail['libraries_after_overlap_gate']} after the overlap gate "
              f"({len(detail['shared_host_species'])} shared species)")
    if not contrast["declared_contrast_reachable"]:
        print(f"  NOTE: the declared primary contrast "
              f"({contrast['declared_primary_contrast']}) is NOT reachable here. "
              "This deposit's axis is captivity, so it answers an "
              "agricultural-vs-wild question instead.")

    print(f"[sieve] wrote {args.out}")
    return 0 if result["status"] == "ok" else 2


def cmd_harmonize_available(args) -> int:
    """Harmonize every suitable deposit found under the given directories."""
    from sieve.harmonize.available import harmonize_available, report_markdown

    report = harmonize_available(args.search_dir, args.out, combine=args.combine)
    text = report_markdown(report)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "harmonized.md").write_text(text)
    print(text)
    print(f"[sieve] wrote {out / 'harmonized.md'}")
    built = [e for e in report["datasets"].values() if e["status"] in {"ok", "warning"}]
    if not built:
        return 1
    return 0 if all(e["status"] == "ok" for e in built) else 2


def cmd_assess(args) -> int:
    """Assess every registered candidate against the project's requirements."""
    from sieve.acquire.suitability import SuitabilityError, run_assess

    try:
        report = run_assess(args.registry, out=args.out)
    except SuitabilityError as exc:
        print(f"[sieve] {exc}")
        return 1

    print(report["markdown"] if args.print_report else "")
    tiers = report["tiers"]
    for tier in ("tier1_primary", "tier1_pending_label", "tier2_aggregate",
                 "blocked", "undetermined", "unusable"):
        if tiers.get(tier):
            print(f"[sieve] {tier}: {tiers[tier]}")

    geo = report["geography"]
    if geo["located"]:
        print(f"[sieve] geography: {geo['china']} China, "
              f"{geo['non_china']} elsewhere "
              f"({geo['china_share']:.0%} China)")
    if report["out"]:
        print(f"[sieve] wrote {report['out']}")

    # A candidate the registry cannot place is a gap in the registry, not a
    # failure of the scan: exit 2 so a pipeline notices without treating it
    # as an error.
    return 2 if tiers.get("undetermined") else 0


def cmd_bibliography(args) -> int:
    """Build a Word study list from the screening registry or bare identifiers."""
    from sieve.acquire.bibliography import BibliographyError, run_bibliography

    try:
        report = run_bibliography(
            out=args.out,
            registry=args.registry,
            dois=args.doi,
            pmcids=args.pmcid,
            include=args.only,
            exclude_statuses=args.exclude_status,
            title=args.title,
            subtitle=args.subtitle,
            offline=args.offline,
        )
    except BibliographyError as exc:
        print(f"[sieve] {exc}")
        return 1

    print(f"[sieve] wrote {report['out']}")
    print(f"[sieve] {report['records']} records, "
          f"{report['with_abstract']} with a retrieved abstract, "
          f"{report['with_curated_note']} with a screening note")
    print(f"[sieve] sample size: {report['sample_size_checked']} counted by us, "
          f"{report['sample_size_extracted']} read from an abstract (marked CHECK)")
    if report["with_problems"]:
        print(f"[sieve] {report['with_problems']} records have gaps, "
              "listed in the document")
    return 0


def cmd_build_xiang(args) -> int:
    """Build canonical tables from the Xiang et al. 2026 Wuhan/Shenzhen deposit."""
    from sieve.harmonize.xiang2026 import DepositError, run_build_xiang2026

    try:
        result = run_build_xiang2026(args.deposit_dir, args.out)
    except DepositError as exc:
        print(f"[sieve] {exc}")
        return 1

    summary = result["summary"]
    counts, habitat = summary["counts"], summary["habitat"]
    print(f"  {counts['libraries']} libraries x {counts['viruses']} lineages "
          f"= {counts['detections_cells']} cells "
          f"({counts['detections_positive']} positive, "
          f"{counts['zero_fraction']:.2%} zero)")
    print(f"  repair: restored {summary['repair']['rows_restored']} all-zero rows "
          f"to the published {summary['repair']['rows_published']}")
    print(f"  habitat: {habitat['libraries_habitat_pure']} pure, "
          f"{habitat['libraries_mixed']} mixed -> unknown "
          f"({habitat['animals_in_mixed_libraries']} of {habitat['animals']} animals)")

    contrast = summary["contrast"]
    print(f"  contrast: {contrast['note']}")
    for option in contrast["available_pairs"][:3]:
        a, b = option["pair"]
        print(f"    {a} vs {b}: {option['libraries']} libraries, "
              f"{option['libraries_after_overlap']} after host overlap "
              f"({', '.join(option['host_species_in_both_arms']) or 'no shared host'})")
    print(f"[sieve] wrote {args.out}")
    return 0 if result["status"] == "ok" else 2


def cmd_scan(args) -> int:
    """Retrieve and screen every candidate dataset in the screening registry."""
    import json as _json

    from sieve.acquire import sources
    from sieve.acquire.screen import scan_candidates, scan_report_markdown
    from sieve.core.config import load_config

    cfg = load_config("screening_candidates")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    client = None
    if not args.offline:
        client = sources.HttpClient(
            user_agent="Sieve/0.1 (reproducible research pipeline)",
            offline=False,
        )

    summary = scan_candidates(
        cfg, out, client=client,
        only=args.only.split(",") if args.only else None,
        offline=args.offline,
    )

    for name, e in summary["candidates"].items():
        verdicts = ", ".join(e.get("verdicts", [])) or "-"
        print(f"  {e.get('status'):<22} {name:<28} {verdicts}")

    (out / "scan.md").write_text(scan_report_markdown(summary, cfg), encoding="utf-8")
    (out / "scan.json").write_text(
        _json.dumps(
            {"candidates": summary["candidates"],
             "results": [r.to_dict() for r in summary["results"]],
             "n_screened": summary["n_screened"],
             "n_suitable": summary["n_suitable"]},
            indent=2, default=str),
        encoding="utf-8",
    )
    print(f"[sieve] {summary['n_suitable']} suitable of {summary['n_screened']} "
          f"tables screened; wrote {out / 'scan.md'}")
    return 0


def cmd_fetch(args) -> int:
    """Retrieve the registered deposits and verify them against the lockfile."""
    from sieve.acquire.fetch import FetchError, fetch_registry, report_lines

    try:
        report = fetch_registry(
            registry=args.registry,
            out_dir=args.out_dir,
            lockfile=args.lockfile,
            only=args.only,
            check_only=args.check,
            force=args.force,
            repin=args.repin,
            offline=args.offline,
        )
    except FetchError as exc:
        print(f"[sieve] {exc}")
        return 1

    for line in report_lines(report):
        print(line)

    if report.repinned:
        print(f"[sieve] pinned {len(report.repinned)} artifact(s) in {args.lockfile}")

    failures = report.failures()
    if failures:
        print(f"[sieve] {len(failures)} artifact(s) did not verify:")
        for item in failures:
            print(f"[sieve]   {item.candidate}/{item.name}: {item.outcome}")
        return 1

    # Nothing failed, but something arrived with no checksum to check it
    # against. That is weaker than a pass and is reported as such: exit 2 so
    # a pipeline can tell "verified" from "merely present".
    return 2 if report.status == "unverified" else 0


def cmd_analyze(args) -> int:
    """Build, gate, frame and fit one dataset in a single run."""
    from sieve.analyze import AnalyzeError, report_lines, run_analysis

    try:
        result = run_analysis(
            dataset=args.dataset, out_dir=args.out_dir,
            deposit_dir=args.deposit_dir, models=args.models,
            resolution=args.resolution, draws=args.draws, tune=args.tune,
            chains=args.chains, cores=args.cores, seed=args.seed,
            engine=args.engine, despite_gates=args.despite_gates,
            report=args.report,
        )
    except AnalyzeError as exc:
        print(f"[sieve] {exc}")
        return 1

    for line in report_lines(result):
        print(line)
    # 2, not 1: the run did what it was asked and the data did not clear the
    # gates. That is a finding, not a failure of the command.
    return 0 if result["primary_model_allowed"] else 2


def cmd_engines(args: argparse.Namespace) -> int:
    from sieve.bayesian.fit import available_engines
    from sieve.core.run_record import record_environment

    _print({"engines": available_engines(), "environment": record_environment()})
    return 0


# ---------------------------------------------------------------------------
# parser
# ---------------------------------------------------------------------------
def _common_flags() -> argparse.ArgumentParser:
    """Global presentation flags, accepted on either side of the subcommand.

    `sieve --verbose qc ...` and `sieve qc --verbose ...` both work. The
    defaults are SUPPRESS so that a flag given before the subcommand is not
    overwritten by the subparser's own default when it is absent there.
    """
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--verbose", "-v", action="store_true",
                        default=argparse.SUPPRESS,
                        help="per-step detail on stderr")
    common.add_argument("--quiet", "-q", action="store_true",
                        default=argparse.SUPPRESS,
                        help="suppress all stderr output; JSON only")
    common.add_argument("--no-color", action="store_true",
                        default=argparse.SUPPRESS,
                        help="disable ANSI colour (also honours NO_COLOR)")
    common.add_argument("--no-banner", action="store_true",
                        default=argparse.SUPPRESS,
                        help="suppress the banner, keep progress output")
    return common


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="sieve",
        description="Sieve — reproducible virome ecology and evolution pipeline",
    )
    parser.add_argument("--version", action="store_true", help="print the version and exit")
    _common = _common_flags()
    for action in _common._actions:  # same flags before the subcommand
        parser._add_action(action)
    sub = parser.add_subparsers(dest="command")

    p = sub.add_parser("simulate", parents=[_common], help="generate deterministic synthetic source data")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--sites", type=int, default=12)
    p.add_argument("--libraries", type=int, default=120)
    p.add_argument("--viruses", type=int, default=30)
    p.add_argument("--seed", type=int, default=20250101)
    p.set_defaults(func=cmd_simulate)

    p = sub.add_parser("acquire", parents=[_common], help="download sources and write the manifest and inventory")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--mode", choices=["processed_only", "raw_reads"], default="processed_only")
    p.add_argument("--offline", action="store_true")
    p.add_argument("--synthetic", action="store_true")
    p.add_argument("--seed", type=int, default=20250101)
    p.add_argument("--libraries", type=int, default=120)
    p.add_argument("--viruses", type=int, default=30)
    p.set_defaults(func=cmd_acquire)

    p = sub.add_parser("inventory", parents=[_common], help="inventory a raw-data directory")
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--out-dir", required=True)
    p.set_defaults(func=cmd_inventory)

    p = sub.add_parser("harmonize", parents=[_common], help="build the canonical tables")
    p.add_argument("--inventory", required=True)
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--overrides", default=None)
    p.add_argument("--allow-role-guess", action="store_true",
                   help="allow table roles to be guessed from the inventory (test use)")
    p.add_argument("--skip-approval", action="store_true",
                   help="do not require human approval of the mapping (test use)")
    p.add_argument("--synthetic", action="store_true")
    p.set_defaults(func=cmd_harmonize)

    p = sub.add_parser("qc", parents=[_common], help="evaluate the mandatory data gates")
    p.add_argument("--processed-dir", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--synthetic", action="store_true")
    p.add_argument("--fail-on-critical", action="store_true")
    p.add_argument("--dataset", default=None,
                   help="dataset id whose declared habitat contrast to test "
                        "(see dataset_contrasts in config/viral_filters.yaml)")
    p.set_defaults(func=cmd_qc)

    p = sub.add_parser("matrix", parents=[_common], help="build the analysis frame and detection matrix")
    p.add_argument("--processed-dir", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--resolution", choices=["lineage", "family", "strict"], default="lineage")
    p.add_argument("--synthetic", action="store_true")
    p.add_argument("--dataset", default=None,
                   help="dataset id whose declared habitat contrast to use "
                        "(see dataset_contrasts in config/viral_filters.yaml)")
    p.set_defaults(func=cmd_matrix)

    p = sub.add_parser("bayesian", parents=[_common], help="fit the hierarchical detection models")
    p.add_argument("--frame", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--models", nargs="*", default=None)
    p.add_argument("--prior-variant", default="regularizing")
    p.add_argument("--engine", default="auto", choices=["auto", "pymc_nuts", "polya_gamma_gibbs"])
    p.add_argument("--draws", type=int, default=None)
    p.add_argument("--tune", type=int, default=None)
    p.add_argument("--chains", type=int, default=None)
    p.add_argument("--cores", type=int, default=None,
                   help="sampler worker processes; use 1 if PyMC's "
                        "multiprocessing pool dies with EOFError")
    p.add_argument("--seed", type=int, default=None)
    p.add_argument("--host-covariance", default=None)
    p.add_argument("--truth", default=None, help="synthetic ground-truth JSON for recovery")
    p.add_argument("--processed-dir", default=None)
    p.add_argument("--no-sensitivity", action="store_true")
    p.add_argument("--skip-primary", action="store_true",
                   help="descriptive output only (used when a critical QC gate failed)")
    p.add_argument("--synthetic", action="store_true")
    p.set_defaults(func=cmd_bayesian)

    p = sub.add_parser("connectivity", parents=[_common], help="posterior cross-host connectivity")
    p.add_argument("--posterior-dir", required=True)
    p.add_argument("--model", default="M3")
    p.add_argument("--frame", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--permutations", type=int, default=500)
    p.add_argument("--seed", type=int, default=20250101)
    p.add_argument("--host-covariance", default=None)
    p.add_argument("--synthetic", action="store_true")
    p.set_defaults(func=cmd_connectivity)

    p = sub.add_parser("evolution", parents=[_common], help="alignment, phylogeny and selection analyses")
    p.add_argument("--processed-dir", required=True)
    p.add_argument("--sequences", default=None)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--host-newick", default=None)
    p.add_argument("--connectivity", default=None)
    p.add_argument("--synthetic", action="store_true")
    p.set_defaults(func=cmd_evolution)

    p = sub.add_parser("validate", parents=[_common], help="held-out cross-validation and calibration")
    p.add_argument("--frame", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--posterior-dir", default=None)
    p.add_argument("--model", default="M3")
    p.add_argument("--group-columns", nargs="*", default=["site_id"])
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--cores", type=int, default=None,
                   help="sampler worker processes; use 1 if folds fail with EOFError")
    p.add_argument("--engine", default="auto")
    p.add_argument("--draws", type=int, default=None)
    p.add_argument("--tune", type=int, default=None)
    p.add_argument("--chains", type=int, default=None)
    p.add_argument("--synthetic", action="store_true")
    p.set_defaults(func=cmd_validate)

    p = sub.add_parser("design", parents=[_common],
                       help="design analysis on synthetic deposits (never a real estimate)")
    p.add_argument("study", choices=["recover", "design"])
    p.add_argument("--out-dir", default="results/simulation")
    p.add_argument("--replicates", type=int, default=30)
    p.add_argument("--draws", type=int, default=600)
    p.add_argument("--tune", type=int, default=600)
    p.add_argument("--chains", type=int, default=2)
    p.add_argument("--overwrite", action="store_true",
                   help="replace an existing run made with a different replicate count")
    p.set_defaults(func=cmd_design)

    p = sub.add_parser("report", parents=[_common], help="generate figures, tables and legends")
    p.add_argument("--compare", action="append", default=None, metavar="DIR",
                   help="another results directory to draw alongside this one; "
                        "repeat it once per deposit. Every panel that a deposit "
                        "has a value for shows it.")
    p.add_argument("--results-dir", required=True)
    p.add_argument("--out-dir", default=None)
    p.set_defaults(func=cmd_report)

    p = sub.add_parser("schema", parents=[_common], help="print or render the canonical data dictionary")
    p.add_argument("--markdown", default=None, help="write Markdown to this path")
    p.set_defaults(func=cmd_schema)

    p = sub.add_parser("screen", parents=[_common],
                       help="screen candidate dataset files for the three-state requirement")
    p.add_argument("paths", nargs="+", help="files or directories to screen")
    p.add_argument("--sheet", default=None,
                   help="workbook sheet name or index; default screens every sheet")
    p.add_argument("--out", default=None, help="directory for screening.md and screening.json")
    p.set_defaults(func=cmd_screen)

    p = sub.add_parser("scan", parents=[_common],
                       help="retrieve and screen the candidate datasets in the registry")
    p.add_argument("--out", default="results/scan", help="output directory")
    p.add_argument("--only", default=None, help="comma-separated candidate names")
    p.add_argument("--offline", action="store_true",
                   help="screen what is already downloaded; fetch nothing")
    p.set_defaults(func=cmd_scan)

    p = sub.add_parser("build-xiang", parents=[_common],
                       help="build canonical tables from the Xiang et al. 2026 deposit")
    p.add_argument("deposit_dir",
                   help="directory holding supplementary_data_1.xlsx, "
                        "supplementary_data_2.xlsx and OTUtable.xlsx")
    p.add_argument("--out", default="results/harmonize_xiang2026",
                   help="output directory for the canonical tables and diagnostics")
    p.set_defaults(func=cmd_build_xiang)

    p = sub.add_parser("build-xin", parents=[_common],
                       help="build canonical tables from the Xin et al. 2025 deposit")
    p.add_argument("deposit_dir",
                   help="directory holding the Springer supplementary tables "
                        "41467_2025_66462_MOESM{4,6}_ESM.xlsx")
    p.add_argument("--out", default="results/harmonize_xin2025",
                   help="output directory for the canonical tables and diagnostics")
    p.set_defaults(func=cmd_build_xin)

    p = sub.add_parser("build-he", parents=[_common],
                       help="build canonical tables from the He et al. 2022 deposit")
    p.add_argument("deposit_dir",
                   help="directory holding mmc1.xlsx, mmc2.xlsx and the SRA "
                        "RunInfo CSVs for PRJNA793740 and PRJNA795267")
    p.add_argument("--out", default="results/harmonize_he2022",
                   help="output directory for the canonical tables and diagnostics")
    p.add_argument("--zoo-habitat", default="unknown",
                   choices=["unknown", "settlement", "agricultural", "greenspace",
                            "industrial", "wild"],
                   help="habitat category for the 33 zoo libraries. Default "
                        "'unknown' keeps them out of every contrast: a zoo "
                        "enclosure sits in a settlement but exposes its animals "
                        "to keepers and imported feed, not to the city")
    p.set_defaults(func=cmd_build_he)

    p = sub.add_parser("harmonize-available", parents=[_common],
                       help="harmonize every suitable deposit found on disk")
    p.add_argument("search_dir", nargs="+",
                   help="one or more directories to search for deposits")
    p.add_argument("--out", default="results/harmonize_all",
                   help="output directory; each dataset gets its own subdirectory")
    p.add_argument("--combine", action="store_true",
                   help="also write the concatenated canonical tables")
    p.set_defaults(func=cmd_harmonize_available)

    p = sub.add_parser("assess", parents=[_common],
                       help="score every registered candidate against the "
                            "project's requirements")
    p.add_argument("--registry", default="config/screening_candidates.yaml",
                   help="a screening registry YAML")
    p.add_argument("--out", default=None,
                   help="write the markdown report here")
    p.add_argument("--print-report", action="store_true",
                   help="print the full report as well as the summary")
    p.set_defaults(func=cmd_assess)

    p = sub.add_parser("bibliography", parents=[_common],
                       help="write a Word study list from the screening registry")
    p.add_argument("--registry", default=None,
                   help="a screening registry YAML; one entry per candidate")
    p.add_argument("--doi", nargs="*", default=None,
                   help="DOIs to describe instead of a registry")
    p.add_argument("--pmcid", nargs="*", default=None,
                   help="PMC identifiers to describe instead of a registry")
    p.add_argument("--only", nargs="*", default=None,
                   help="restrict a registry run to these candidate keys")
    p.add_argument("--exclude-status", nargs="*", default=None,
                   help="skip candidates with these statuses, e.g. literature_only")
    p.add_argument("--out", default="results/study_list.docx",
                   help="output .docx path")
    p.add_argument("--title", default="Study list",
                   help="document title")
    p.add_argument("--subtitle", default=None,
                   help="optional italic line under the title")
    p.add_argument("--offline", action="store_true",
                   help="skip all network calls; use only the registry's own fields")
    p.set_defaults(func=cmd_bibliography)

    p = sub.add_parser("fetch", parents=[_common],
                       help="download the registered deposits into a durable "
                            "directory and verify them against the lockfile")
    p.add_argument("--registry", default="config/screening_candidates.yaml",
                   help="a screening registry YAML")
    p.add_argument("--out-dir", default="data/external",
                   help="where the deposits live; one directory per candidate")
    p.add_argument("--lockfile", default="config/deposits.lock.json",
                   help="the checksum lockfile")
    p.add_argument("--only", nargs="*", default=None,
                   help="candidate ids to fetch; default is every candidate "
                        "that carries an artifact")
    p.add_argument("--check", action="store_true",
                   help="verify what is on disk without downloading anything")
    p.add_argument("--force", action="store_true",
                   help="re-download even when the file is already present")
    p.add_argument("--repin", action="store_true",
                   help="accept a changed deposit and overwrite its checksum")
    p.add_argument("--offline", action="store_true",
                   help="refuse every network call")
    p.set_defaults(func=cmd_fetch)

    p = sub.add_parser("analyze", parents=[_common],
                       help="build, gate, frame and fit one dataset in a "
                            "single run")
    p.add_argument("--dataset", required=True,
                   help="dataset id; must have a declared contrast and a "
                        "registered builder")
    p.add_argument("--out-dir", default=None,
                   help="output root; defaults to results/<dataset>")
    p.add_argument("--deposit-dir", default=None,
                   help="deposit directory; defaults to data/external/<dataset>")
    p.add_argument("--models", nargs="*", default=None)
    p.add_argument("--resolution", choices=["lineage", "family", "strict"],
                   default="lineage")
    p.add_argument("--draws", type=int, default=None)
    p.add_argument("--tune", type=int, default=None)
    p.add_argument("--chains", type=int, default=None)
    p.add_argument("--cores", type=int, default=None)
    p.add_argument("--seed", type=int, default=None)
    p.add_argument("--engine", choices=["auto", "pymc_nuts", "polya_gamma_gibbs"],
                   default="auto")
    p.add_argument("--report", action="store_true",
                   help="also run connectivity, cross-validation and the "
                        "figures (slower; needed for Figures 3 and 5)")
    p.add_argument("--despite-gates", action="store_true",
                   help="fit even though a critical QC gate failed; the "
                        "result is labelled and the gate is unchanged")
    p.set_defaults(func=cmd_analyze)

    p = sub.add_parser("engines", parents=[_common], help="report the available samplers and environment")
    p.set_defaults(func=cmd_engines)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    console.configure(
        color=False if getattr(args, "no_color", False) else None,
        verbose=getattr(args, "verbose", False),
        quiet=getattr(args, "quiet", False),
    )

    if getattr(args, "version", False):
        import sieve

        print(sieve.__version__)
        return 0
    if not getattr(args, "func", None):
        parser.print_help()
        return 1

    if not getattr(args, "no_banner", False):
        console.banner(getattr(args, "command", None), console.describe_inputs(args))

    return int(args.func(args) or 0)


if __name__ == "__main__":
    raise SystemExit(main())
