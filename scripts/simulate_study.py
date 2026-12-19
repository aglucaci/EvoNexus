#!/usr/bin/env python
"""Design analysis for the settlement-versus-wild contrast.

A thin wrapper around ``sieve.simulation.study``, kept because the manuscript
and the commit history refer to it by this path. The studies themselves, and
every rule about what their output may be used for, live in the package:

    python scripts/simulate_study.py recover --replicates 40
    sieve design recover --replicates 40        # the same run

Neither study produces an estimate of the real habitat effect, and no output
of this script may be reported as one. Every row carries ``synthetic=True``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

from sieve.core.config import load_config  # noqa: E402
from sieve.simulation import StudySettings, run_study  # noqa: E402

OUT = ROOT / "results" / "simulation"
CONFIG = ROOT / "config" / "simulation.yaml"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("study", choices=["recover", "design"])
    ap.add_argument("--replicates", type=int, default=30)
    ap.add_argument("--draws", type=int, default=600)
    ap.add_argument("--tune", type=int, default=600)
    ap.add_argument("--chains", type=int, default=2)
    ap.add_argument("--overwrite", action="store_true",
                    help="replace an existing run made with a different replicate count")
    args = ap.parse_args()

    priors_cfg = load_config("priors")
    priors = priors_cfg["variants"][priors_cfg["default"]]
    settings = StudySettings(replicates=args.replicates, draws=args.draws,
                             tune=args.tune, chains=args.chains)

    print(f"running the {args.study} study ({args.replicates} replicates)",
          file=sys.stderr)
    summary = run_study(
        study=args.study, out_dir=OUT, simulation_config=CONFIG, priors=priors,
        settings=settings, overwrite=args.overwrite,
        progress=lambda msg: print(f"  {msg}", file=sys.stderr),
    )
    print(json.dumps({"wrote": summary["wrote"], "rows": summary["rows"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
