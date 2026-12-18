# Figure plan — conclusions first

The old order was a pipeline diagram: sampling, then inference, then
connectivity, then evolution, then validation. It walked the reader through
*how the code runs*, and the finding — that neither deposit can answer the
question — arrived in fragments across Figures 1 and 2, if at all.

This order states the conclusion in Figure 1 and then spends four figures
earning it. Each figure answers one question a sceptical reader asks next,
in the order they would ask it.

**The claim being supported:** *the two best available deposits cannot
estimate the habitat–detection association this project was built to test,
and the one contrast that looks positive is not distinguishable from zero.*

---

## Figure 1 — The result

> **Neither deposit answers the question, and neither contrast excludes zero.**

| panel | content | what it establishes |
|---|---|---|
| **a** | The two posterior contrasts, point estimate and 95% HDI, against a zero line. He agricultural−wild 0.0045 [−0.0082, 0.0157]; Xiang settlement−greenspace 0.0590 [−0.0120, 0.1268]. | The headline. Both intervals cross zero. |
| **b** | Gate outcome grid: seven gates × two datasets, pass / warn / fail, with the failing margin printed (He G5 29.1% vs 30%; Xiang G4 7 libs vs 15, 66.2% vs 70%). | Neither deposit is admissible, and *why*, in measured quantities. |
| **c** | Target estimand versus what each deposit can reach: a three-level bar (settlement / agricultural / greenspace / wild) showing which arms exist where. | The deposits do not compare what the project set out to compare. |
| **d** | Exclusion waterfall for both, source records → modelled cells. He 24,378 → 10,094; Xiang 2,380 → 703. | How little survives, and that habitat labelling is the lossy step. |

Panel **a** is the figure. Everything else in the set exists to make it
believable or to explain why it is not more than it is.

---

## Figure 2 — Is the comparison admissible?

> **The sampling design decides this before any model is fitted.**

| panel | content | what it establishes |
|---|---|---|
| **a** | Libraries per habitat per dataset, with the `unknown` fraction kept visible. | Xiang's G4 failure made visual: 30 settlement against 7 greenspace, 23 unknown. |
| **b** | Host species × habitat matrix, shared species highlighted. | The decisive panel. Xiang 95.6% of libraries in species at both poles; He 29.1%. |
| **c** | Effective sequencing depth by habitat. | Xiang's settlement arm is ~3× shallower yet detects more — the confound runs *against* the result. |
| **d** | Geographic distribution of sites by habitat. | Habitat is not a proxy for one city or province. |

Reordered from the old Figure 1 so that **b**, the panel that decides whether
either contrast is a within-species comparison, is no longer third.

---

## Figure 3 — How the estimate is built

> **From raw detections to a standardised contrast.**

| panel | content | what it establishes |
|---|---|---|
| **a** | Raw per-library detection rates by habitat. | The unadjusted picture, and the five-fold baseline difference between deposits. |
| **b** | Posterior standardised detection probability per pole. | What g-computation does to **a**: a common reference population, new site, new batch. |
| **c** | The contrast, overall and by family. | The estimate itself. **Legend must state** the family rows are one `beta_U` rescaled, not independent tests. |
| **d** | Model ladder ELPD: M0 → M1 → M2 → M3. | He: host/tissue +35, site +0.36, habitat +92 — geography alone does not explain detection. Xiang: M3 − M0 = 2.52 ± 2.19, not distinguishable. |

Panel **d** is new to this position. It answers "could this be place rather
than habitat?" with a number, immediately after showing the estimate.

---

## Figure 4 — What could explain it away?

> **Every restriction that removes one explanation.**

| panel | content | what it establishes |
|---|---|---|
| **a** | Sensitivity forest: three priors × four restrictions, against zero. | Every row crosses zero for both deposits. |
| **b** | Overlap-only contrast beside the unrestricted one. | He 0.0066 vs 0.0045; Xiang 0.0575 vs 0.0590 — **not** an artefact of comparing different species. |
| **c** | Depth-matched contrast beside the unrestricted one. | Not explained by sequencing effort. |
| **d** | The two restrictions that are *not estimable*, named with their reason. | `no_pools`: all 68 Xiang and all 239 He libraries are pools. An absence stated, not hidden. |

Panel **d** is deliberate. A sensitivity panel that silently omits the
analyses it could not run overstates the ones it could.

---

## Figure 5 — Is the model itself trustworthy?

> **Convergence, calibration, and predictive check.**

| panel | content | what it establishes |
|---|---|---|
| **a** | Convergence gates per model: R̂, bulk ESS, tail ESS against their thresholds. | Both primary models pass at 1000/4. He M2 fails R̂ 1.0122. |
| **b** | Held-out calibration, predicted versus observed, five site folds. | Well calibrated out of sample at the site level. |
| **c** | Posterior predictive check per habitat pole. | The model reproduces the data it was fit to — the weakest claim here, labelled as such. |
| **d** | Held-out site folds: Brier score against mean log predictive density. | Per-fold predictive performance, and which site folds are hardest. |

**Panel d was planned as the 500-draw versus 1000-draw contrast and is not
that.** That comparison is the sharpest thing we could show here — Xiang's
interval excluded zero unconverged and includes it converged — but the
pipeline keeps only the latest fit per model, so the reduced-setting
posterior no longer exists to plot. Drawing it would mean re-running the
ladder at 500 draws and storing both. Until that is built, panel d shows the
held-out folds and the instability is reported in the text instead.

---

## Figure 6 — Cross-host connectivity *(optional, demoted)*

Was Figure 3. Kept because it generates, but with 2–3 host species per deposit
after the contrast restriction it is a thin result and should probably be
supplementary. **Recommend moving to S6** unless a reviewer asks for it.

## Not generated — viral evolutionary structure

Was Figure 4. Requires sequence data neither deposit provides through the
current acquisition path (He's reads are 423.6 GB across 239 SRA runs; Xiang's
are at GSA `CRA027291`). Emitted as an explicit placeholder.

---

## What changes in the code

- `config/figures.yaml`: the five specifications are renumbered and their
  panels reassigned; `Figure1` becomes a results figure requiring
  `habitat_contrast`, `qc_report` and the waterfall rather than the raw tables.
- `reporting/figures.py`: `figure1` is new; the old `figure1` becomes
  `figure2`; the old `figure2` splits into `figure3` (estimate) and `figure4`
  (sensitivity); `figure5` gains the convergence and draws-comparison panels;
  connectivity moves to `figure6`.
- A results figure needs numbers from **both** datasets, which the
  `ArtifactStore` could not see — it is rooted at one results directory.
  `sieve report` now takes `--compare <results-dir>`, and every builder
  receives that second store. Rendering one column would have looked like a
  one-deposit study.

## The explainer layer

Every figure carries a **takeaway band** under its title: one or two sentences
saying what the panels add up to, computed from the figure's own numbers where
it can be (Figure 1 counts how many deposits have an interval containing
zero). Every panel carries a **caption** underneath saying what it means in
words a reader who does not know this pipeline can follow -- what a line
touching zero implies, why dropped rows are not absences, what a rung of the
model ladder buys.

The rule for both: state the reading, not the mechanics. The axis labels
already say what is plotted.

## Status

Built and verified on both deposits. Figures 1-6 generate; Figure 7 emits as
a placeholder, as expected. Figure 5d is the one panel that departs from the
plan above, for the reason given there.
