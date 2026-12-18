# Results — working draft

**Status: not a releasable result set.** Both analysed deposits are stopped by
a critical QC gate, and every fit reported here was produced with
`--despite-gates`. The samplers now converge at the configured settings, so
the numbers are no longer unreliable for *that* reason — but the deposits
still fail the gates that decide whether the comparison is admissible at all,
and that is not something more draws can fix. Every number below is a
description of the data in hand. None of it is an estimate this project would
publish.

**Headline: neither contrast is distinguishable from zero.** He 0.0045
[−0.0082, 0.0157]; Xiang 0.0590 [−0.0120, 0.1268]. Xiang's interval excluded
zero before the sampler converged and does not after.

Two deposits were built and run:

| | He et al. 2022 | Xiang et al. 2026 |
|---|---|---|
| contrast | agricultural vs wild | settlement vs greenspace |
| what it actually compares | captivity | urbanisation |
| libraries modelled | 206 (175 / 31) | 37 (30 / 7) |
| cells | 10,094 | 703 |
| lineage units | 49 | 19 |
| host species | 18 | 3 |
| QC verdict | **STOP** (G5) | **STOP** (G4) |

Neither reaches the project's shipped estimand, settlement versus wild: He has
no settlement arm, Xiang no wild arm. The contrasts above are the nearest
estimable pair in each deposit and are declared per dataset in
`config/viral_filters.yaml`, with the rationale carried into every run record.
They are not interchangeable with each other and neither is a substitute for
the shipped estimand.

---

## Figure 1 — Sampling structure of the analysed libraries

*What was actually sampled, and where is the habitat contrast estimable?*

### 1a. Geographic distribution of sampling sites by habitat

He spans 239 sites across Chinese provinces, most heavily Zhejiang:Jinhua
(36), Fujian:Zhangzhou (21), Shandong:Weifang (13). Habitat resolves to 175
agricultural, 31 wild, 33 unknown.

Xiang spans 68 sites in two cities, by district: Wuchang (12), Longgang (12),
Hongshan (11), Jianghan (11), Guangming (6), Bao'an (6). Habitat resolves to
30 settlement, 8 industrial, 7 greenspace, 23 unknown.

The panel should show habitat as the fill and leave the unknown fraction
visible rather than dropping it — in Xiang the unknowns (23 of 68) are a third
of the deposit and are the proximate reason G4 fails.

### 1b. Host species × habitat overlap matrix

This is the panel that decides whether either contrast is a within-species
comparison or a between-species one wearing a habitat label.

- **He: 2 species at both poles** — *Erinaceus amurensis* and *Hystrix
  brachyura* — covering 60 of 206 habitat-classified libraries, **29.1%**.
- **Xiang: 2 species at both poles** — *Rattus norvegicus* and *R. tanezumi* —
  covering **95.6%** of libraries.

He's 29.1% against a 30% floor is the entire reason that deposit stops. The
panel should be drawn so that reading off the shared-species fraction is
immediate, because that fraction is the finding.

### 1c. Effective sequencing depth by habitat

Median effective depth:

| | exposed pole | reference pole |
|---|---|---|
| He | agricultural 18.07 M | wild 20.48 M |
| Xiang | settlement 4.13 M | greenspace 13.79 M |

**Xiang's depth imbalance runs against its own result.** Settlement libraries
are sequenced roughly three times shallower than greenspace libraries, yet
detect more. Depth and detection are positively related, so this confound
works to *suppress* the settlement–greenspace difference, not inflate it. The
same holds weakly for He, where the wild pole is slightly deeper and detects
less. This is worth stating explicitly in the legend: it is the one structural
feature of either deposit that argues the observed differences are not
artefacts of effort.

(It is not a clean adjustment — depth enters the model as `log_depth_z` — but
the direction of the imbalance is informative on its own.)

### 1d. Exclusion waterfall

| stage | He libs / lineages / cells | Xiang libs / lineages / cells |
|---|---|---|
| source records | 239 / 102 / 24,378 | 68 / 35 / 2,380 |
| known habitat | 206 / 102 / 21,012 | 45 / 35 / 1,575 |
| single documented host | 206 / 102 / 21,012 | 45 / 35 / 1,575 |
| eligible viral lineages | 206 / 98 / 20,188 | 45 / 35 / 1,575 |
| assessable cells | 206 / 98 / 20,188 | 45 / 35 / 1,575 |

The modelled frames are smaller still — 10,094 and 703 cells — because the
frame keeps only the two contrast poles, dropping `unknown` and, for Xiang,
`industrial`. The waterfall should carry that final step so the gap between
"assessable" and "modelled" is not left for the reader to infer.

Habitat is the only materially lossy stage in either deposit: 33 of 239
libraries in He, 23 of 68 in Xiang.

---

## Figure 2 — Bayesian inference of habitat-associated detection

*Does detection probability differ between habitats under comparable sampling?*

### 2a. Raw per-library detection rates

He: 0.0187 overall; agricultural 0.0196, wild 0.0138. Per-library rates are
mostly 0 or 1–5 detections out of 49 lineages; the maximum is 0.102.

Xiang: 0.1010 overall; settlement 0.1070, greenspace 0.0752. Per-library rates
range 0 to 0.263 of 19 lineages.

The two deposits differ roughly five-fold in baseline detection, which is why
the panel needs per-dataset axes and why the two contrasts should never be
plotted on a shared scale.

### 2b. Posterior standardized detection probability by habitat

| | exposed | reference |
|---|---|---|
| He | 0.0223 [0.0178, 0.0272] | 0.0176 [0.0076, 0.0303] |
| Xiang | 0.1241 [0.0751, 0.1860] | 0.0641 [0.0195, 0.1137] |

Both reference poles are much wider than their exposed poles — 31 and 7
libraries respectively. The panel should show the full posterior, not a bar
with an error whisker, because the asymmetry in precision *is* the sampling
story.

### 2c. Posterior habitat contrast, overall and by family

| | difference | 95% HDI | p(direction) | odds ratio |
|---|---|---|---|---|
| He | 0.0045 | −0.0082, 0.0157 | 0.782 | 1.45 [0.55, 2.59] |
| Xiang | 0.0590 | −0.0120, 0.1268 | 0.954 | — |

(Converged settings. Both include zero.)

Xiang's HDI excludes zero by 0.0008 — about one part in eighty of its width.
That should be reported as "excludes zero at the chosen settings", not as a
positive finding, and the figure should not lean on it.

**At converged settings it does not exclude zero.** The 500-draw/2-chain fit
above failed every convergence gate. Re-run at the configured settings — 1000
draws, 1000 tuning, 4 chains — **Xiang's gates pass** (M0: R̂ 1.0044, bulk ESS
670, tail ESS 1220; M3: R̂ 1.0083, bulk 720, tail 1070) and the contrast is:

| | difference | 95% HDI | p(direction) |
|---|---|---|---|
| 300 draws, 2 chains (not converged) | 0.0581 | −0.0091, 0.1303 | — |
| 500 draws, 2 chains (not converged) | 0.0600 | **0.0008**, 0.1249 | 0.974 |
| **1000 draws, 4 chains (converged)** | **0.0590** | **−0.0120, 0.1268** | **0.954** |

The point estimate is stable to three decimal places across all three. The
interval is not, and the converged one **includes zero**. The exclusion at 500
draws was an artefact of an unconverged sampler, exactly as the 300-draw run
suggested it might be.

Taken with the prior sensitivity (tight priors give 0.0325) and the
restrictions in 2d (overlap-only, depth-matched and drop-rare all include
zero), the conclusion is settled: **Xiang's contrast is not distinguishable
from zero.** Report it as an imprecise positive-leaning association — point
estimate 0.059, roughly a doubling of detection probability, but with an
interval that comfortably admits no difference at all.

**A caution about the by-family panel as specified.** Under M3 there is a
single habitat coefficient `beta_U`; the per-family rows are that one
coefficient re-expressed on each family's baseline, not independent per-family
estimates. This is visible in the output: every family in a given dataset
carries an identical `p_direction` (0.781 for He, 0.974 for Xiang). The panel
therefore shows *where a common effect would land given each family's
prevalence*, not which families differ. The largest rows are the commonest
families — Astroviridae (He 0.0095; Xiang 0.1231), Picornaviridae (0.0066;
0.0958), Parvoviridae / Picobirnaviridae — which is what that construction
guarantees. Either the legend says this plainly, or the panel needs a model
with family-varying habitat effects (M4/M5) to mean what the specification
implies. **Recommend the latter before this figure is used.**

**A rendering defect found by drawing it.** The figure code hard-coded
`settlement`/`wild` in nine places. For Xiang this did two things: every axis
and legend read "wild" where the fit was greenspace, and panel 2a selected
libraries by the literal string `"wild"`, so **the 7 greenspace libraries were
absent from the panel entirely** — an empty reference column that looked like
a deposit with one arm. Panel 1b's overlap matrix and 1c's depth violins
dropped the same libraries. Fixed: the figures now read the poles from the run
metadata. This was the seventh place in the codebase carrying that
assumption.

### 2d. Sensitivity

| variant | He | Xiang |
|---|---|---|
| regularizing prior | 0.0047 [−0.0075, 0.0166] | 0.0600 [0.0008, 0.1249] |
| tight prior | 0.0022 (p 0.678) | 0.0325 [−0.0136, 0.0810] (p 0.914) |
| wide prior | 0.0056 (p 0.802) | 0.0820 [0.0015, 0.1562] (p 0.984) |
| overlap-only | 0.0066 [−0.0097, 0.0174], 4,851 cells | 0.0575 [−0.0021, 0.1163], 684 cells |
| no pools | **not estimable** | **not estimable** |
| drop rare lineages | 0.0133, 2,266 cells | 0.1593 [−0.0084, 0.3397], 148 cells |
| depth-matched | 0.0057, 9,604 cells | 0.0736 [−0.0168, 0.1641], 304 cells |

Three things this panel now says that it could not say a week ago:

1. **The overlap-only row is the important one and it had never run.** It
   required the literal habitat levels `settlement` and `wild`, and returned an
   empty frame — reported as "not estimable" — for any other pair. Restricted
   to host species present at both poles, He gives 0.0066 and Xiang 0.0575,
   both close to their unrestricted values. Neither contrast is an artefact of
   comparing different species across habitats. This is the strongest
   statement either deposit supports.
2. **Xiang's interval crosses zero under every restriction.** Overlap-only,
   depth-matched and drop-rare all include zero. Only the unrestricted
   regularizing-prior fit excludes it, and then barely.
3. **"No pools" is not estimable for either deposit, honestly this time.** It
   previously reported a pass over the full unrestricted frame because the
   host table was absent and the restriction silently returned everything. All
   68 Xiang libraries and all 239 He libraries are pools. There is no
   individual-level comparison available in either, so pooling cannot be ruled
   out as a contributor to anything here.

Tight priors roughly halve both estimates, which for Xiang is the difference
between excluding and including zero. With 7 libraries at the reference pole,
the prior is doing visible work.

---

## Figure 3 — Posterior cross-host connectivity

**Generated**, after running `sieve connectivity`, which `sieve analyze` does
not invoke. It should be read with great caution: Xiang has 3 host species (2
after the contrast restriction) and He has 18 but only 2 shared across
habitats. A co-detection matrix over 2–3 species is not a network, and the
panel comparing observed connectivity against a sampling-preserving null has
very little room to show anything. Consider whether this figure earns its
place in a manuscript built on these two deposits.

---

## Figure 4 — Viral evolutionary structure across hosts

**Not generated.** Requires `trees` and `selection_results`. Neither deposit
provides sequence data through the current acquisition path — He's raw reads
are 423.6 GB across 239 SRA runs and were not downloaded; Xiang's are at GSA
`CRA027291`. No placeholder beyond "inputs absent" is warranted.

---

## Figure 5 — Model validation and predictive performance

### 5a. Model comparison (ELPD)

At converged settings, with the full ladder fitted for He:

| | M0 | M1 | M2 | M3 | M3 obs. with k > 0.7 |
|---|---|---|---|---|---|
| He | −922.12 | −886.82 | −886.46 | **−794.59** | 1 |
| Xiang | −184.67 | — | — | **−182.15** | 0 |

He's ladder is informative: host and tissue (M0 → M1) buy 35 ELPD units;
adding site (M1 → M2) buys essentially nothing, 0.36; and the habitat term
with the host × family interaction (M2 → M3) buys 92. Geography alone does
not explain detection in this deposit, which is a point in favour of the
contrast not being a confound for place.

Xiang's M3 beats M0 by 2.52 against a standard error of 2.19 — not
distinguishable. Its 703 cells over 37 libraries cannot prefer the
hierarchical model.

**These two tell opposite stories.** He's hierarchical structure is strongly
justified: 127 ELPD units at a standard error of 17.6. Xiang's is not
distinguishable from the pooled model — 2.47 at a standard error of 2.19 —
which is what 703 cells over 37 libraries should be expected to support. Any
claim resting on M3 structure in Xiang is resting on a model its data cannot
prefer.

These are PSIS-LOO. An earlier version of this table was plain
importance-sampled LOO with no Pareto smoothing, because ArviZ was being
called without a posterior group, failing, and being reported as "ArviZ is not
installed" — which it was not. The corrected numbers barely move, but they now
carry the diagnostic that matters: at 500 draws He's M3 had **13 observations with Pareto k > 0.7**. At
converged settings that falls to **1**, which is what more draws should do to
an importance-sampling diagnostic. The earlier figure was a symptom of the
sampler, not of the data. Xiang has none in either model.

### 5b. Calibration

**Generated.** Five site-held-out folds. Predicted-versus-observed tracks the
diagonal closely across the full predicted range (He: predicted 0.003 to
0.089 against observed 0.003 to 0.091), so the model is well calibrated out of
sample at the site level. Brier scores across folds span 0.0151–0.0195 and
mean log predictive density −0.0725 to −0.0918; folds 3 and 4 are the weaker
pair on both measures.

This initially failed on all five folds with `EOFError` — the same dead PyMC
worker pool that `--cores 1` fixes for fitting, except `sieve validate` had no
such option. It reported `not_estimable`, which read as "the data cannot
support this" rather than "the sampler died".

### 5c. Posterior predictive checks

Both pass. Observed detection rate sits inside the replicate distribution for
each pole (He: 0.0196 / 0.0138 observed against replicate ranges spanning
roughly 0.015–0.025 and 0.004–0.027; Xiang: 0.1070 / 0.0752 against roughly
0.072–0.140 and 0.023–0.165). Observed lineages per library: He 0.92, Xiang
1.92. 200 replicates each.

The model reproduces the data it was fit to. This is the weakest of the
validation claims and should be labelled as such — it says nothing about the
habitat contrast.

### 5d. Held-out predictive scores

**Generated** — see 5b; panel d plots the five folds in Brier score against
mean log predictive density.

---

## Diagnostics (Table S3)

| | max R̂ | min bulk ESS | min tail ESS | divergences | gate |
|---|---|---|---|---|---|
At the configured settings — 1000 draws, 1000 tuning, 4 chains — the gates
pass for every model but one:

| | max R̂ | bulk ESS | tail ESS | divergences | gate |
|---|---|---|---|---|---|
| He M0 | 1.0069 | 612 | 870 | 3 | **pass** |
| He M1 | 1.0079 | 919 | 801 | 3 | **pass** |
| He M2 | 1.0122 | 457 | 495 | 1 | **fail** (R̂) |
| **He M3** | **1.0043** | **632** | **1197** | 1 | **pass** |
| Xiang M0 | 1.0044 | 670 | 1220 | 5 | **pass** |
| **Xiang M3** | **1.0083** | **720** | **1070** | 2 | **pass** |

**Both primary models converge.** M2 is the one failure, on R̂ 1.0122 against
a 1.01 ceiling — worth re-running at more draws if M2 is to be reported, but
it is not the primary model and M3, which nests it, converges cleanly.

For comparison, the earlier 500-draw/2-chain runs failed every gate on ESS
(137–267 against a floor of 400). Their point estimates were fine; their
intervals were not — see Figure 2c, where the unconverged fit excluded zero
and the converged one does not.

---

## What this draft actually establishes

1. **The pipeline runs end to end on real deposits**, from pinned download to
   posterior, in one command.
2. **Neither deposit can answer the question the project was built to ask.**
   He compares captivity, Xiang compares urbanisation, and the shipped
   estimand needs a deposit with both a settlement and a wild arm.
3. **Both stop at QC on specific, measured grounds** — He at 29.1% shared-host
   coverage against a 30% floor, Xiang at 7 reference libraries against a floor
   of 15 and 66.2% habitat classification against 70%. No threshold was moved
   to let either through.
4. **The association that looked positive is not distinguishable from zero.**
   At converged settings Xiang's settlement–greenspace difference is 0.0590
   [−0.0120, 0.1268]. It is not driven by between-species comparison, and is
   not explained by sequencing effort, which runs against it — both real
   points in its favour, and both worth reporting. But the interval includes
   zero at converged settings, under tighter priors, and under every
   restriction, and it rests on 7 reference libraries. Report it as an
   imprecise positive-leaning association, never as a detected difference.

The honest summary is that this is a feasibility result about the available
data, not a finding about viral ecology.

## Before any of this is used

- ~~Re-fit both at configured settings~~ — done; both primary models converge.
  M2 for He still fails R̂ and needs more draws if it is to be reported.
- Identify He's 13 Pareto k > 0.7 observations and show them in Figure 5a.
- Decide whether Figure 2c needs M4/M5, or a legend saying it is one
  coefficient re-expressed.
- Treat Xin et al. 2025 as the priority acquisition: 42 viral lineages
  (recently corrected down from a mis-recorded 77), and the only candidate
  that could carry the shipped estimand if a habitat label can be obtained.
