# Workflow

## Pipeline DAG

```
                    ┌──────────────────────────┐
                    │ 01 ACQUIRE_DATA          │  manifest + raw files
                    │                          │  + inventory of real headers
                    └────────────┬─────────────┘
                                 ▼
                    ┌──────────────────────────┐
                    │ 02 HARMONIZE_METADATA    │  canonical tables + crosswalk
                    │    (blocks until the     │
                    │     mapping is approved) │
                    └────────────┬─────────────┘
                                 ▼
                                 ▼
                                      ┌────────────────────┐
                                      │ 04 CREATE_MATRIX   │
                                      │    library×lineage │
                                      └─────────┬──────────┘
                                                ▼
                                            ┌────────────────────┐
                                            │ 05 RUN_QC_GATES    │
                                            │    G1 … G7         │
                                            └─────────┬──────────┘
                                   pass ◄─────────────┴─────────────► fail
                                    ▼                                  ▼
                        ┌───────────────────────┐        ┌────────────────────────┐
                        │ 06 FIT_MODEL M0…M5    │        │ descriptive branch,    │
                        │    prior check,       │        │ labelled, no habitat   │
                        │    diagnostics,       │        │ effect estimated       │
                        │    contrast, sensitivity│      └───────────┬────────────┘
                        └───────┬───────────────┘                    │
             ┌──────────────────┼──────────────────┐                 │
             ▼                  ▼                  ▼                 │
┌─────────────────────┐ ┌───────────────┐ ┌─────────────────┐        │
│ 07 RUN_EVOLUTION    │ │ 09 CONNECTIV. │ │ 10 CROSS_VALID. │        │
│    align/tree/select│ │    + nulls    │ │    held-out site│        │
└──────────┬──────────┘ └───────┬───────┘ └────────┬────────┘        │
           └────────────────────┴──────────────────┴─────────────────┘
                                 ▼
                    ┌──────────────────────────┐
                    │ 11-12 GENERATE_REPORT    │  Figures 1-5, Tables, legends
                    └──────────────────────────┘
```

Render the real DAG with `nextflow run . -profile test -with-dag dag.html`.

The curated viral catalog has no process of its own: harmonization produces
`processed/viruses.*` with eligibility flags and exclusion reasons, and a
process that only copied it under another name would add a failure mode
without adding information.

### Publishing contract

Each process writes into a stage-named directory (`acquisition/`,
`processed/`, `qc/`, `matrix/`, `bayesian/`, …) and publishes to
`params.outdir` itself, so results land at `results/<profile>/<stage>/`.
Naming the stage in both the output path and `publishDir` would produce
`results/acquisition/acquisition/`.

### Nextflow and Java versions

`nextflow.config` declares `nextflowVersion '>=24.04.0'`, and CI runs the test
profile on both that end of the range and the current stable release.

Two independent constraints apply:

* **Parser.** Nextflow's strict syntax (25.10 onwards) rejects constructs the
  older parser accepted — `include` inside a workflow body, `return` in a
  workflow body, and `workflow.onComplete` as a script-level statement. The
  pipeline avoids all three, and avoids the newer `env('VAR')` output form
  that older releases lack, so one source tree satisfies both.
* **Java.** Nextflow bundles its own Groovy, and a JDK newer than a given
  release supports fails with `Unsupported class file major version` before
  any pipeline code is read. Java 25 (class file major version 69) requires
  Nextflow 26 or newer; Nextflow 24.x and 25.x need Java 17–24. CI therefore
  pairs each Nextflow version with a JDK it supports.

To test a specific version locally, `NXF_VER` selects it:

```bash
NXF_VER=24.10.5 nextflow run . -profile test
```

If that fails with a class-file-version error, your JDK is newer than that
Nextflow release supports — use a current Nextflow, or an older JDK.

## Processes

| Process | Module | Label | Does |
| --- | --- | --- | --- |
| `ACQUIRE_DATA` | acquisition | network | Manifest, raw download, inventory |
| `DOWNLOAD_READS` | acquisition | network | SRA FASTQ (`raw_reads` only; output unused — see below) |
| `HARMONIZE_METADATA` | metadata | light | Canonical tables + crosswalk |
| `RUN_QC_GATES` | metadata | light | G1–G7, QC report, waterfall |
| `CREATE_MATRIX` | viromics | light | Analysis frame per resolution |
| `FIT_MODEL` | statistics | heavy | M0–M5, contrast, sensitivity |
| `COMPUTE_CONNECTIVITY` | statistics | standard | C(i,j) and nulls |
| `CROSS_VALIDATE` | statistics | heavy | Held-out site/region scores |
| `BUILD_HOST_PHYLOGENY` | phylogenetics | light | Host covariance for M5 |
| `RUN_EVOLUTION` | phylogenetics | heavy | MAFFT, IQ-TREE 2, HyPhy |
| `GENERATE_REPORT` | reporting | light | Figures, tables, legends |
| `RENDER_DATA_DICTIONARY` | reporting | tiny | Generated schema docs |

## Parameters

See [`params.yaml`](../params.yaml) for a commented template and
[`nextflow.config`](../nextflow.config) for defaults.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `acquisition_mode` | `processed_only` | `raw_reads` downloads unused FASTQ and is refused by default |
| `allow_unused_read_download` | `false` | Permit `raw_reads` anyway, to cache FASTQ for your own use |
| `container` | `null` | Image for `-profile docker/singularity`; none is published |
| `require_mapping_approval` | `true` | Harmonization stops until a human approves the mapping |
| `fail_on_critical_gate` | `false` | Skip the primary model vs. abort the run |
| `models` | `[M0..M4]` | Ladder members to fit |
| `primary_model` | `M3` | Model behind the primary estimand |
| `prior_variant` | `regularizing` | `regularizing`, `tight` or `wide` |
| `engine` | `auto` | `pymc_nuts` preferred when installed |
| `draws` / `tune` / `chains` / `seed` | 1000/1000/4/20250101 | Sampler settings |
| `resolutions` | `[lineage, family, strict]` | Lineage resolutions; the first drives modelling |
| `permutations` | `500` | Connectivity permutation null |
| `cv_group_columns` / `cv_folds` | `[site_id, region]` / 5 | Held-out grouping |
| `sequences` / `host_newick` | `null` | Optional evolutionary inputs |

## Running without Nextflow

Every process is a thin wrapper around one CLI subcommand, so the whole
pipeline can be driven directly — useful for debugging a single step:

```bash
sieve acquire      --out-dir results/x/acquisition --synthetic --offline
sieve harmonize    --inventory results/x/acquisition/inventory.json \
                      --raw-dir  results/x/acquisition/raw \
                      --out-dir  results/x/processed --skip-approval --synthetic
sieve qc           --processed-dir results/x/processed --out-dir results/x/qc --synthetic
sieve matrix       --processed-dir results/x/processed --out-dir results/x/matrix --synthetic
sieve bayesian     --frame results/x/matrix/analysis_frame_lineage \
                      --out-dir results/x/bayesian --models M0 M3 --synthetic
sieve connectivity --posterior-dir results/x/bayesian --model M3 \
                      --frame results/x/matrix/analysis_frame_lineage \
                      --out-dir results/x/connectivity --synthetic
sieve validate     --frame results/x/matrix/analysis_frame_lineage \
                      --out-dir results/x/validation --posterior-dir results/x/bayesian --synthetic
sieve evolution    --processed-dir results/x/processed --out-dir results/x/evolution --synthetic
sieve report       --results-dir results/x
```

`sieve --help` lists every subcommand.

## Resources

`conf/base.config` defines `tiny`, `light`, `standard`, `heavy` and `network`
labels; each profile overrides them. On SLURM, set `SIEVE_QUEUE` and
`SIEVE_CLUSTER_OPTS`. Network processes are rate-limited (`maxForks`) to
stay inside NCBI's unauthenticated limits.

## A stage that does not exist

`DOWNLOAD_READS` is the only process whose output feeds nothing. It retrieves
SRA FASTQ into `${params.datadir}/raw/sra/`, and the DAG stops there: no
process maps, assembles or thresholds those reads. The library × lineage
response, and the distinction between an assay-tested negative and an
`unassessable` cell that gate G3 checks, both come from the published
deposit's screening metadata rather than from reads Sieve processed itself.

Reconstructing detections independently would mean adding a reference-panel
build, a mapping step, and explicit depth and coverage-breadth thresholds —
and then rewriting G3 against those thresholds instead of against the
deposit's metadata. Until that exists, `raw_reads` is a download mode, not an
analysis mode, and the pipeline says so rather than implying otherwise.

## Running a real dataset

Every real run names its dataset. The project's shipped estimand is
settlement versus wild, and **neither built deposit can reach it** — He 2022
has no settlement arm, Xiang 2026 has no wild arm — so a run left on the
default produces a one-armed frame that `build_analysis_frame` refuses to
call estimable.

The pair for each dataset is declared under `dataset_contrasts` in
`config/viral_filters.yaml` and selected with `--dataset`. An id with no entry
is an error rather than a fall back to the default: falling back is exactly
how the empty contrast happens. The declared `rationale` is copied into the
run record and the QC report, so a result always travels with the reason its
estimand was chosen.

One command runs the whole chain:

```bash
sieve analyze --dataset he2022_game_animals
```

That builds, gates, frames and fits under `results/<dataset>/`, resolving the
contrast once and passing it to every stage. Swap the id for
`wuhan_shenzhen_megacities` to run the other deposit. If the deposit is not on
disk yet it says so and names the fetch command.

Add `--report` to also run connectivity, cross-validation and the figures:

```bash
sieve analyze --dataset he2022_game_animals --despite-gates --cores 1 --report
```

Figures land in `results/<dataset>/report/figures/` as PDF, SVG and PNG, with
their source tables beside them. Figure 3 needs connectivity and Figure 5
needs the cross-validation folds, so without `--report` both are emitted as
"not generated" placeholders — which reads as a limitation of the data rather
than a stage that was never run. Cross-validation is the slow part.

**A failed critical gate stops the fit.** That is the pipeline's own rule —
`on_critical_failure.stop_primary_model` — not something the wrapper invents,
and neither built deposit currently passes it. The command exits 2, which
means "it ran, and the data did not clear the gates"; exit 1 is reserved for a
run that could not start. To fit anyway, say so:

```bash
sieve analyze --dataset he2022_game_animals --despite-gates --cores 1
```

The posterior is then written with the QC verdict beside it and the report
prints `QC STOP`. Nothing about the gate changes.

### Output, colour and verbosity

Every command prints a banner to **stderr** with the version, the platform and
what the invocation was pointed at, then progress as it runs. The command's
**result is JSON on stdout and nothing else**, so the two never mix:

```bash
sieve qc --processed-dir results/he/processed --out-dir results/he/qc --dataset he2022_game_animals | jq .primary_model_allowed
```

| flag | effect |
|---|---|
| `-v`, `--verbose` | per-step detail on stderr |
| `-q`, `--quiet` | no stderr at all; JSON only |
| `--no-color` | plain text (also honours `NO_COLOR`) |
| `--no-banner` | drop the banner, keep progress |

All four are accepted on either side of the subcommand. Colour switches off by
itself when stderr is not a terminal, so redirected logs stay clean.

Progress lines are tagged by what they are: `OK`, `WARN`, `GATE` for a gate's
verdict on the data, and `ERROR` for a genuine failure of the software. A
`GATE` line is not an error — see the QC stop above.

### The stages separately

The four stages remain available on their own, which is what you want when
re-running one of them against an existing build:

```bash
sieve fetch --only he2022_game_animals
```

```bash
sieve build-he data/external/he2022_game_animals --out results/he/processed
```

```bash
sieve qc --processed-dir results/he/processed --out-dir results/he/qc --dataset he2022_game_animals
```

```bash
sieve matrix --processed-dir results/he/processed --out-dir results/he/matrix --dataset he2022_game_animals
```

```bash
sieve bayesian --frame results/he/matrix/analysis_frame_lineage.parquet --out-dir results/he/bayesian --models M0 M3 --cores 1
```

For Wuhan/Shenzhen, substitute `build-xiang`,
`data/external/wuhan_shenzhen_megacities` and
`--dataset wuhan_shenzhen_megacities`.

`--cores 1` is not a performance setting. PyMC's multiprocessing pool dies
with an `EOFError` on this machine for the larger frame, and a dead worker
surfaces as a missing output file rather than a clear failure, so the
sequential path is the reliable one.

### The gates still decide

`sieve qc` is not a formality that a `--dataset` flag clears. With the
declared pair, both deposits reach the gates on their own terms and both are
stopped by one:

| | G4 Exposure | G5 Overlap | verdict |
|---|---|---|---|
| He 2022, agricultural vs wild | pass — 175 / 31 libraries | **fail** — 29.1% of libraries in overlap-supported species, against a 30% floor | STOP |
| Xiang 2026, settlement vs greenspace | **fail** — 7 greenspace libraries against a floor of 15; 66.2% habitat-classified against 70% | — | STOP |

`primary_model_allowed` is `false` for both, so the pipeline routes to the
descriptive branch and no habitat effect is claimed. Neither threshold was
moved to change that. A gate tuned until the data passes is not a gate, and
He failing by nine tenths of a percentage point is precisely the case where
moving it would be most tempting and least defensible.

The Bayesian stage can still be run by hand, as above, and both datasets fit.
What comes out is a description of an under-powered comparison, not a
released result: the posterior is real, the QC verdict next to it says why it
is not reportable, and both belong in the same sentence.
