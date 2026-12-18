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


> **Figure order changed on 2026-12-18.** The set now states the conclusion
> first and spends the remaining figures supporting it. See
> `docs/FIGURE_PLAN.md` for the skeleton and for the one panel that departs
> from it.

## Figure 1 — The result

Neither deposit can estimate the association this project was built to test,
and neither contrast is distinguishable from zero.

**(a)** He 2022, agricultural minus wild: **0.0045 [-0.0082, 0.0157]**,
p_direction 0.782. Xiang 2026, settlement minus greenspace: **0.0590
[-0.0120, 0.1268]**, p_direction 0.954. Both 95% HDIs cross zero.

**(b)** Seven gates against each deposit. He fails G5 (overlap), with 29.1%
of libraries in host species present at both poles against a floor of 30%,
and warns on G6 for having no batch variable. Xiang fails G4 (exposure) on
two counts: 7 greenspace libraries against a floor of 15, and 66.2% of
libraries carrying a classified habitat against a floor of 70%. Each
failing cell prints the value it reached and the bound it had to clear, so
He's one-point miss on G5 is distinguishable from Xiang's halved G4. Every
posterior in this document was therefore fitted under `--despite-gates`.
These are not released estimates.

**(c)** The shipped estimand is settlement versus wild. He holds agricultural
(175) and wild (31); Xiang holds settlement (30) and greenspace (7). **No
deposit holds both arms of the target contrast.**

**(d)** He goes from 24,378 source cells across 239 libraries to 20,188
assessable cells across 206; Xiang from 2,380 across 68 to 1,575 across 45,
and to 703 cells across 37 libraries at lineage resolution. Habitat
labelling is the lossy step in both.

## Figure 2 — Is the comparison admissible?

**(a)** Libraries per habitat, with the unclassified fraction kept visible —
the quantity behind Xiang's G4 failure.

**(b)** The decisive panel. He: only *Erinaceus amurensis* and *Hystrix
brachyura* appear at both poles, 29.1% of libraries. Xiang: *Rattus
norvegicus* and *R. tanezumi* carry 95.6%. He's contrast is therefore
substantially between species rather than within them; Xiang's is not.

**(c)** Median effective depth. He: agricultural 18.07M, wild 20.48M.
Xiang: **settlement 4.13M against greenspace 13.79M**. Xiang's higher-
detection arm is the ~3x shallower one, so the depth confound runs against
the observed direction rather than producing it.

**(d)** Site geography. He's deposit carries no usable coordinates, so this
panel is empty for it — a gap in the deposit, not a failure of the figure.

## Figure 3 — How the estimate is built

**(a)** Unadjusted per-library detection rates, **(b)** the same quantity
standardized by g-computation to a common reference population at a new site
and a new batch, **(c)** the contrast overall and re-expressed per viral
family.

Panel c's family rows are **one habitat coefficient evaluated at each
family's baseline**, not independent tests: they share a p_direction (0.782
for He, 0.954 for Xiang). The panel is annotated to say so. Separating them
would require M4 or M5.

**(d)** The model ladder, which answers whether the signal is place rather
than habitat. He: M0 -922.12, M1 -886.82, M2 -886.46, M3 -794.59. Host and
tissue buy 35 ELPD; **site alone buys 0.4; habitat plus host-by-family buys
91.9.** Geography does not account for the structure. Xiang: M0 -184.45,
M3 -182.10, difference 2.35 against dse 2.20 — not distinguishable.

## Figure 4 — What could explain it away?

**(a)** Every prior variant and restriction that could be fitted. Every
restriction crosses zero for both deposits. **One prior variant does not:**
Xiang under the wide prior gives 0.0840 [0.0041, 0.1629], p_direction 0.984.
An effect that appears only under the weakest shrinkage is a statement about
the prior, not about the data.

**(b)** Overlap-only, the restriction that answers panel 2b: He 0.0065
[-0.0087, 0.0202] over 4,851 cells against 0.0045 unrestricted; Xiang 0.0583
[-0.0098, 0.1248] over 684 cells against 0.0590. Restricting to shared host
species moves neither estimate materially.

**(c)** Depth-matched: He 0.0057 over 9,604 cells, Xiang 0.0706 over 304.
Not explained by sequencing effort.

**(d)** What could not be run. `no_pools` is **not estimable for either
deposit**: all 239 He libraries and all 68 Xiang libraries are pools, so
nothing remains after the restriction. Stated in its own panel so the rows
above are not read as covering it.

## Figure 5 — Is the model itself trustworthy?

**(a)** Convergence at the configured settings (1000 draws, 1000 tune, 4
chains). He M0, M1 and M3 pass; **He M2 fails on R-hat 1.0122** against the
1.01 threshold despite clearing ESS, and is drawn in the failure colour.
Xiang M0 and M3 pass.

**(b)** Held-out calibration tracks the diagonal: He predicted 0.0022-0.0888
against observed 0.0030-0.0921 over ten bins, across five site-held-out
folds.

**(c)** Posterior predictive check — the weakest claim in the set, since it
reproduces data the model was fit to.

**(d)** Per-fold performance. He Brier 0.0151-0.0195, mean lpd -0.0722 to
-0.0920, AUC 0.726-0.825. Xiang held-out mean lpd -0.2655, Brier 0.0744, AUC 0.786.

### The instability that is not in the figure

Xiang's contrast **excluded zero at 500 draws** (0.0600 [0.0008, 0.1249]) and
includes it at 300 (0.0581 [-0.0091, 0.1303]) and at the converged 1000/4
setting. The exclusion was an artefact of an unconverged sampler. This was
planned as Figure 5d, but the pipeline retains only the latest fit per model,
so the reduced-setting posterior is no longer available to plot. It is
reported here instead.

## Figure 6 — Cross-host connectivity (demoted)

Generates for both deposits, but with two to three host species per deposit
after the contrast restriction it is a thin result. Recommended for
supplementary.

## Figure 7 — Viral evolutionary structure (not generated)

Emits as an explicit placeholder. Neither deposit provides sequence data
through the current acquisition path.

## What can be said

Neither deposit supports a released estimate. He fails on host overlap,
Xiang on exposure, and the target settlement-versus-wild contrast exists in
neither. Where estimates were produced under `--despite-gates`, both cross
zero and stay crossing zero under every restriction that could be fitted.
The one result that appeared to exclude zero did so because the sampler had
not converged.
