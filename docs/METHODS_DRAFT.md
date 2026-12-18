# Methods — working draft

## The problem the model is built around

Published virome surveys report what was *found*. They rarely report what was
looked for and not found, and almost never distinguish that from what was
never looked for at all. A naive matrix of library × viral lineage therefore
has three kinds of cell collapsed into two: a detection, a genuine negative,
and an absence of evidence. Treating the third as a zero is the single
largest source of spurious habitat association in this literature, because
screening effort is not distributed at random across habitats — urban rodents
and wild carnivores are not assayed for the same panels at the same depths.

The model is organised around keeping those three states apart.

## Response and eligibility

For library *l* and viral lineage unit *v*, the response `Y_lv` takes one of
three states:

- **positive** — the lineage was detected in that library;
- **negative** — the lineage was screened for in that library at adequate
  depth and not detected;
- **unassessable** — the lineage was never screened in that library, or the
  library's effective sequencing depth falls below the floor.

**Only positive and negative cells enter the likelihood.** Unassessable cells
are held as missing and are never imputed as zeros
(`unassessable_policy: missing`). A dataset that cannot distinguish these
three states cannot be analysed here at all; this is the decisive
inclusion criterion applied during screening, and it is what disqualifies most
published deposits.

Effective depth is defined as non-host, non-rRNA reads, with total clean reads
as a recorded fallback where the published tables give nothing better. The
floor is 10⁶ reads. Because the fallback changes what the depth covariate
means, which definition was used is written into the QC report and the model
metadata for every run.

Eligibility is applied once, when the analysis frame is built, so that every
model in the ladder sees exactly the same set of observations. This is what
makes the LOO comparisons below well defined.

## Likelihood

Over eligible cells,

$$Y_{lv} \sim \mathrm{Bernoulli}(p_{lv})$$

$$\mathrm{logit}(p_{lv}) = \alpha + a_{f(v)} + a_v + \beta_U U_l + b_{h(l)}
+ \kappa_{h(l),f(v)} + c_{t(l)} + g_{r(l)} + \gamma_D \log D_l
+ \gamma_N \log N_l + \gamma_T T_l + \theta^\top E_l$$

where

| term | meaning |
|---|---|
| $\alpha$ | intercept |
| $a_{f(v)}$, $a_v$ | varying intercepts by viral family and by lineage nested within family |
| $\beta_U U_l$ | the habitat contrast: $U_l = 1$ at the exposed pole, $0$ at the reference pole |
| $b_{h(l)}$ | varying intercept by host species |
| $\kappa_{h(l),f(v)}$ | shrinkage-regularised host × viral-family interaction |
| $c_{t(l)}$ | varying intercept by tissue |
| $g_{r(l)}$ | varying intercept by sampling site |
| $\gamma_D \log D_l$ | effective sequencing depth |
| $\gamma_N \log N_l$ | pool size — number of animals in the library |
| $\gamma_T T_l$ | standardised collection time |
| $\theta^\top E_l$ | site-level ecological covariates |

Varying effects use a non-centred parameterisation. This is not a stylistic
choice: the host × family interaction is sparse — most host-by-family
combinations are never observed — and the centred form samples it badly.

$\beta_U$ is a single coefficient shared across families and lineages. Two
consequences follow and both matter when reading results. Per-family contrasts
derived from the fitted model are that one coefficient re-expressed on each
family's baseline prevalence, not independent per-family estimates; and any
claim that habitat association differs *between* families requires M4/M5, not
M3.

## The habitat contrast is declared per dataset

$U_l$ is not a fixed pair of levels. The project's target estimand is
settlement versus wild, but a deposit that lacks one of those arms cannot
reach it, and silently falling back to the default produces a one-armed frame.
Each dataset therefore declares its own pair under `dataset_contrasts` in
`config/viral_filters.yaml`, together with a rationale, and a dataset with no
declared pair is an error rather than a fallback. The declared rationale is
copied into the run record and the QC report, so an estimate never travels
without the reason its estimand was chosen.

The two deposits analysed here declare `agricultural` vs `wild` (He et al.
2022 — a captivity contrast) and `settlement` vs `greenspace` (Xiang et al.
2026 — an urbanisation contrast). **These are not the same estimand and
neither is the shipped one.**

## Model ladder

Six nested models, all sharing one likelihood and one eligible-observation
set:

| | adds | purpose |
|---|---|---|
| **M0** | intercept, family, lineage, depth, pool size, time, batch | viral identity and measured technical effort only |
| **M1** | host species, tissue | sample composition |
| **M2** | site | habitat is not confounded with place |
| **M3** | host × family interaction, **habitat** | **primary comparison** |
| **M4** | ecological covariates | ecological explanation; requires covariates |
| **M5** | host phylogenetic covariance | replaces exchangeable host effects; requires a host phylogeny |

M3 is the primary model, M4 the ecological one. The ladder exists so that the
habitat term is introduced *after* technical effort, sample composition and
geography have each been given their chance to explain detection — and so
that the improvement attributable to habitat can be read off a comparison
rather than asserted.

## Priors

All continuous predictors are standardised (mean 0, sd 1) on the modelled
subset, so priors are on the standardised scale. The default `regularizing`
variant is weakly informative and data-independent:

- intercept ~ Normal(−3.0, 1.5) — centred on a low baseline detection rate
- $\beta_U$ ~ Normal(0, 1.0)
- varying-effect scales ~ HalfNormal(1.0), batch 0.75, host × family
  interaction 0.5
- covariate coefficients ~ Normal(0, 1.0); time and ecology Normal(0, 0.5)

Two sensitivity variants are fitted as standard: `tight` (habitat $\beta$
sd 0.5, scales halved) and `wide` (habitat $\beta$ sd 2.5, scales doubled).

A prior predictive check runs before fitting. If the implied marginal
detection rate falls outside [0.0005, 0.35] the pipeline warns, on the grounds
that priors implying implausible virome prevalence before seeing data are a
defect regardless of what the posterior looks like.

## Standardisation: what the reported contrast actually is

Comparing raw detection rates between habitats compares two differently
composed samples. The reported contrast is instead a **g-computation**: the
fitted model predicts detection for a *common* reference population of library
profiles, once with $U = 1$ and once with $U = 0$, and the difference is taken
within each posterior draw.

The reference population is built from the modelled libraries, restricted by
default to host species observed at **both** poles, capped at 120 profiles.
Site and batch are set to held-out levels (`__new_site__`, `__new_batch__`),
so the prediction is for a new site and a new sequencing run rather than for
any site in the data.

Reported quantities are the standardised detection probability at each pole,
their difference, $\beta_U$ on the log-odds scale, and the odds ratio — each
with a 95% HDI and the posterior probability of direction.

**This is an observational association standardised to a common sampling
distribution. It is not a causal effect of urbanisation**, and that caveat is
attached to the estimate in the run record rather than left to the write-up.

## Quality gates

Seven gates run before the primary model, over the built tables:

| | gate | what it asserts |
|---|---|---|
| G1 | Identifiers | keys resolve and are unique |
| G2 | Biological structure | host, tissue and lineage assignments are coherent |
| G3 | Detection validity | the three-state response is well formed |
| G4 | **Exposure** | both poles have enough libraries, and enough libraries carry a habitat label |
| G5 | **Overlap** | enough libraries belong to host species present at both poles |
| G6 | Sample dependence | a batch variable exists to absorb run-level effects |
| G7 | Viral classification | lineages map to the declared viral families |

G4 and G5 are assertions about a *specific habitat pair*, and take the
resolved contrast as an argument — they are not properties of a dataset in the
abstract. A critical failure sets `primary_model_allowed` false and the
primary model is not run. `--despite-gates` overrides this; the resulting
posterior is labelled and the QC verdict travels beside it.

**No gate threshold is adjusted to admit a dataset.** Both deposits analysed
to date fail — one by 0.9 percentage points — and both remain failed.

## Fitting and convergence

PyMC NUTS, with a Pólya-Gamma Gibbs sampler as a fallback where PyMC is
unavailable. Configured settings are 1000 draws, 1000 tuning iterations, 4
chains, `target_accept` 0.9, `max_treedepth` 12.

Results are released only if every convergence gate is satisfied: $\hat{R}
\leq 1.01$, bulk and tail ESS $\geq 400$, divergences $\leq 0.5\%$ of draws,
tree-depth hits $\leq 5\%$.

## Model comparison and sensitivity

Models are compared by PSIS-LOO with pointwise log-likelihoods, reporting
`elpd_loo`, `p_loo`, standard error, pairwise differences with their standard
errors, and Pareto-k warnings. Where PSIS-LOO cannot be computed the pipeline
falls back to plain importance-sampled LOO and records that the result lacks
Pareto smoothing and k diagnostics, with the reason — a result computed
without those diagnostics is never presented as if it had them.

Every fit is accompanied by sensitivity analyses along three axes: prior
variant (regularizing / tight / wide), lineage resolution (lineage / family /
strict), and four restrictions —

- **overlap_only** — host species observed at both poles, which tests whether
  the contrast rests on a within-species comparison;
- **no_pools** — single-animal libraries only;
- **drop_rare_lineages** — lineages with ≥ 5 detections;
- **depth_matched** — the overlapping effective-depth range across poles.

A restriction that leaves nothing to fit is reported as `not estimable` with
the reason, not omitted and not silently returned unrestricted.

## Reproducibility

Deposits are fetched by `sieve fetch` against a registry of candidates and
pinned by SHA-256 in `config/deposits.lock.json`; a download that fails its
pin is never written. A whole dataset runs as `sieve analyze --dataset <id>`,
which builds, gates, frames and fits under one output root with the contrast
resolved once. Every stage writes a run record naming its inputs, resolved
contrast, configuration and software versions.
