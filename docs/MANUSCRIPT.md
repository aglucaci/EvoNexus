# Can public viromes bridge viral ecology and human health? A pre-specified, gated reanalysis of the settlement-versus-wild contrast

**Alexander G. Lucaci**

*Weill Cornell Medicine, New York, NY, USA*

**Correspondence:** Alexander G. Lucaci, agl4001@med.cornell.edu

> **Draft status.** Every number in this manuscript is read from the
> artifacts in `results/`, and was last checked against them on 2026-12-19
> by the comparison in `scripts/` rather than by hand. Nothing here is a
> released estimate: both library-level deposits are stopped by a critical
> data gate, and every posterior reported below was obtained by overriding
> that stop with `--despite-gates`.

---

## Abstract

One Health virology is held back less by a shortage of sequence than by the
fragmentation of sequence from the ecological context that gives it meaning.
Whether animals living alongside people carry more detectable viruses than
their conspecifics in unmodified habitat is the simplest question at that
interface, with direct bearing on spillover risk, and published
metatranscriptomic surveys appear to answer it. We asked whether they
actually can, and we treated the answer as a measurement of how far
viral-ecology data have been integrated rather than as a null result. We specified the estimand —
the difference in per-library virus detection probability between settlement
and wild habitat, standardized to a common sampling population — and built a
pipeline that refuses to estimate it unless the data can distinguish three
states: virus detected, virus screened for and absent, and never screened at
adequate depth. Seven pre-specified gates test that and six further
conditions before any model is fitted. Of the deposits we could obtain, two
reached the modelling stage. Neither holds both arms of the target contrast:
He et al. (2022) has no settlement arm, Xiang et al. (2026) no wild arm. Each
was therefore run on its nearest estimable contrast, and each is stopped by a
different critical gate — He on host overlap (29% of libraries in host
species sampled at both poles, against a 30% floor), Xiang on exposure (7
greenspace libraries against a floor of 15). Fitted anyway, neither contrast
is distinguishable from zero: He, agricultural minus wild, 0.0045 (95% HDI
−0.0082 to 0.0157); Xiang, settlement minus greenspace, 0.0590 (−0.0120 to
0.1268). An apparent exclusion of zero in the Xiang contrast proved to be an
artefact of an unconverged sampler: refitting that contrast over four chain
lengths and six sampler seeds, 24 fits, reproduces it in none of them. Simulation at He's exact shape shows
these nulls were close to inevitable: at He's own estimated effect size, that
design excludes zero in 25% of replicates, so the larger of the two deposits
could not have detected the effect it itself estimates. A design sweep finds no
combination of library count and host overlap we simulated that reaches 80%
power at that effect. A third deposit, published as habitat strata, carries the
non-built arm the other two lack; its contrast excludes zero, but the
exclusion rests entirely on one pathogen with a known field reservoir.

We conclude that the binding constraint is deposit design — the publication
of habitat labels at the sequencing unit, and of explicit negatives — and not
sample size, model choice, or analytical effort. Every failure we document
is a point where ecological metadata and molecular data were separated at
deposition and could not be rejoined afterwards. We offer the gate framework
as a reusable, pre-specified test of whether a given deposit can carry an
eco-epidemiological claim, and state the two changes to deposition practice
that would remove the constraint.

---

## Introduction

Virology's environmental, animal and human domains have accumulated data far
faster than they have accumulated the means to combine them. The consequence
is familiar in the One Health literature: viral diversity is catalogued in one
place, exposure and habitat in another, and the eco-epidemiological questions
that motivate both — where spillover pressure concentrates, which interfaces
deserve surveillance — are answered by argument across the gap rather than by
estimation within a single model. Systems virology has the molecular
resolution to trace lineages across species boundaries, but a lineage
trajectory becomes an ecological statement only when the libraries carrying it
also carry where the animal lived, what else was screened for, and at what
depth.

Environmental metatranscriptomics has shown what the integrated version
looks like. The Urban & Peri-urban RNA Virus Atlas assembled 2,922
metatranscriptomic samples across 102 cities in 31 countries, spanning
human-dense settings and the peri-urban surroundings, and recovered 54,945 RNA
viruses of which 77% were previously unobserved — together with host-association
analyses identifying vertebrate- and pathogen-related viral diversity [14]. The
reason that atlas can speak to an urban gradient at all is a property of its
design rather than of its scale: the exposure contrast was a sampling variable
from the outset, so every sequenced unit carries the setting it came from.

Animal-host surveys are where the same gradient matters most for spillover, and
it is there that the joint is usually broken. Metatranscriptomic surveys of wild
and synanthropic mammals now routinely report hundreds of viral lineages across
hundreds of hosts, and routinely frame their findings in terms of human
proximity. The inferential step from
such a survey to a statement about habitat is rarely made explicit. It
requires, at minimum, that the deposit distinguish a virus that was looked
for and not found from a virus that was never looked for, that habitat be
recorded at the unit the sequencing was done on, and that the same host
species be sampled on both sides of the comparison.

These are not analytical preferences. A detection matrix that records only
positives cannot support a detection probability at all, because every
unobserved cell is simultaneously consistent with a true negative and with an
unscreened one; imputing zeros resolves that ambiguity by assumption rather
than by evidence. Nor are they satisfied by effort: no amount of sequencing
recovers a habitat label that was never published, and no model recovers a
denominator that was never recorded. They are properties of how a dataset was
deposited, fixed at deposition and unrecoverable afterwards.

We therefore built a pipeline that states its estimand first, then refuses to
estimate it unless seven pre-specified conditions hold — making the
requirements checkable in advance and refusable in public, rather than
discovered during analysis and quietly accommodated. Applied to every
candidate deposit we could obtain, the gates do something more useful than
screening: they localise the break. Each failure names the specific joint
between ecological metadata and molecular data that was not made, and
quantifies how far the deposit is from making it.

The question we set out to answer was whether virus detection probability
differs between settlement and wild habitat. The question this manuscript
answers is why, across the deposits currently available, that question cannot
yet be asked — and what would have to change, at the point of deposition
rather than at the point of analysis, for it to become answerable.

---

## Methods

The pipeline, thresholds and priors are declared in configuration rather than
in code paths, so every quantity below is reproducible from the repository:
`config/qc_gates.yaml`, `config/priors.yaml`, `config/viral_filters.yaml` and
`config/model_comparisons.yaml`. `docs/STATISTICAL_METHODS.md` carries the
full specification; this section carries enough of it to check the result.

### Candidate screening, and the registry that records it

Datasets were sought that publish a within-study contrast between a
settlement-associated and a wild or forest sampling pole, with library-level
resolution. Candidates were assembled by hand from viral-metagenomic surveys
of wild mammals carrying a habitat or land-use variable, from the reference
lists of those studies, and from the public deposits they cite. Every
candidate is recorded in `config/screening_candidates.yaml` with its
citation, DOI, stated habitat axis, the two arms, the artifacts actually
retrieved and a status.

We state plainly what is and is not reproducible here. The **screening** is:
`sieve scan` retrieves each reachable artifact into its own directory,
assesses it against the criterion below and writes a report, so re-running it
reproduces the survey rather than relying on anyone's memory of what was
checked. The **search** is not. It was not conducted as a registered
systematic review with a recorded query, database set and date, and we make
no completeness claim: a deposit meeting the criterion may exist that we did
not find. What the registry supports is the weaker and still useful claim
that of the candidates we did assess, these are the verdicts and these are
the reasons.

Each candidate was assessed against one decisive criterion, which we call
**Constraint 2**: does the deposit distinguish *detected*, *tested and
absent*, and *never tested*? A deposit that publishes only detections cannot
support a detection probability, because every absent cell is simultaneously
consistent with a true negative and an unscreened one, and no amount of
modelling recovers which. Three further conditions follow it: library-level
habitat assignment rather than a study-level label, a host identification
that supports the overlap condition in gate G5, and sequencing depth
recoverable per library.

Of twenty candidates, five were verified suitable, one suitable after a
documented repair, six verified unsuitable, four could be assessed from the
literature alone, two were blocked by an inaccessible deposit, one published
no usable artifact, and one was reachable but not pursued. Three reached a
fitted model. The registry records the reason in each case, so the claim that
public data cannot answer this question is auditable rather than asserted.

### Harmonization to a canonical schema

Each deposit is read by its own builder and written into five tables with
fixed column names and types: `sites`, `hosts`, `libraries`, `viruses` and
`detections`, with optional `ecology` and `crosswalk`. Downstream stages read
only this schema, so a deposit-specific quirk cannot reach the model without
passing through a named, tested transformation. The schema is printed by
`sieve schema` and enforced on write.

Two builders required decisions worth naming. **Xiang et al. [9]** publish an
OTU table whose library identifiers do not match the manuscript's stated
count; the twelve-library reconstruction is documented and justified under
`repair:` in `config/screening_candidates.yaml`, and the deposit is marked
suitable only after it. **Sun et al. [13]** publish no machine-readable
deposit at all, so Table 1 of the article is transcribed by
`scripts/transcribe_shandong_table1.py`; a test requires the transcribed
per-habitat cells to reproduce every total the published table prints, which
is the only check available when the source is a table in a PDF.
**Guillebaud et al. [15]** is the same case and is transcribed the same way
by `scripts/transcribe_cambodia_table1.py`. There the check is stronger than
a single Total column: the interface columns must sum to the published
Overall column, and the per-genus prevalences and per-interface any-virus
rates stated in the abstract must each fall out of the transcribed cells.

Host species strings are resolved against a controlled vocabulary. A library
from a documented multi-species pool resolves to `mixed` and an unresolved
string to `unknown`; neither ever contributes a species to a host count, so a
lineage seen only in pools reports zero hosts rather than an invented
breadth.

### Observation unit and the three-state response

The unit is a **sequencing library $l$ × viral lineage unit $v$** cell. A
library is one sequenced nucleic-acid preparation from a single animal or a
documented pool; a lineage unit is a published viral lineage, or a viral
family where lineages too rare to support a lineage-specific effect are
pooled. Each cell takes one of three states:

| State | Meaning | Enters the likelihood as |
|---|---|---|
| `positive` | Detection passing mapping-support thresholds, in a screened library | $y_{lv} = 1$ |
| `negative` | Screened against the common panel at adequate depth, not detected | $y_{lv} = 0$ |
| `unassessable` | Not screened for that lineage, or below the effective-depth floor | missing — dropped |

Unassessable cells never enter the likelihood and are never imputed as zeros.
The depth floor is $D_l \ge 10^6$ effective (non-host, non-rRNA) reads. A
positive observed in a library that was not screened for that lineage is
recorded as `positive_outside_assessed_universe` and excluded: counting it
while discarding that library's zeros would bias detection upward precisely
where sequencing effort was lowest.

This is the whole reason the project exists. A matrix of detections alone
cannot support a detection *probability*, because every unobserved cell is
simultaneously consistent with a true negative and an unscreened one.

### Effective sequencing depth and detection validity

Detection probability depends on how hard a library was looked at, so depth
enters the model as a covariate with a free coefficient rather than as an
offset, which would assert a proportionality the data do not establish.
Effective depth $D_l$ is the non-host, non-rRNA read count for library $l$.

Where a deposit publishes depth directly it is used as published. **He et al.
[8]** publish RPM values rather than counts, so per-library depth is taken
from the SRA RunInfo tables for BioProjects PRJNA793740 and PRJNA795267 and
joined on run accession; the builder refuses to proceed when the RunInfo
files are absent, naming the two commands that fetch them, rather than
substituting a nominal depth. Libraries below the floor $D_l \ge 10^6$ are
not downweighted but moved to `unassessable`, because below it a negative
carries almost no information and modelling it as a zero would import that
non-information as evidence of absence.

The screened panel — which lineages a given library was actually tested for —
is the second half of detection validity, and the part deposits most often
omit. Where it is published, a cell outside it is `unassessable`. Where a
deposit publishes detections without the panel, the deposit fails gate G3 and
no model is fitted.

### Likelihood

For library $l$ and lineage unit $v$,

$$Y_{lv} \sim \mathrm{Bernoulli}(p_{lv})$$

$$
\begin{aligned}
\mathrm{logit}(p_{lv}) &= \alpha + a_{f(v)} + a_v + \beta_U U_l \\
 &\quad + b_{h(l)} + \kappa_{h(l),f(v)} + c_{t(l)} + g_{r(l)} + s_{\mathrm{batch}(l)} \\
 &\quad + \gamma_D \log D_l + \gamma_N \log N_l + \gamma_T T_l + \boldsymbol{\theta}^\top E_l
\end{aligned}
$$

| Term | Meaning |
|---|---|
| $\alpha$ | Intercept |
| $a_{f(v)},\; a_v$ | Viral family and lineage varying intercepts |
| $\beta_U U_l$ | Habitat indicator: exposed (1) versus reference (0) |
| $b_{h(l)}$ | Host species |
| $\kappa_{h(l),f(v)}$ | Shrinkage-regularized host × viral-family interaction |
| $c_{t(l)}$ | Tissue group |
| $g_{r(l)},\; s_{\mathrm{batch}(l)}$ | Sampling site and sequencing batch |
| $\gamma_D \log D_l$ | Effective sequencing depth (a free coefficient, not an offset) |
| $\gamma_N \log N_l$ | Pool size, the animals contributing to the library |
| $\gamma_T T_l$ | Standardized collection time |
| $\boldsymbol{\theta}^\top E_l$ | Supported site-level ecological covariates |

Depth enters as an estimated coefficient rather than a fixed offset because
the published RPM denominators are not identical across deposits, and forcing
$\gamma_D = 1$ would assert a proportionality the data do not establish.

The host × family interaction $\kappa_{h,f}$ is not decoration. Without it,
host-sharing predictions are driven by overall differences in host and
lineage detection frequency rather than by lineage-specific host
associations, so the connectivity analysis would measure sampling effort
rather than biology.

### Priors

All continuous predictors are standardized on the modelled subset, so priors
are on the standardized scale.

| Parameter | Prior |
|---|---|
| $\alpha$ | $\mathcal{N}(-3,\; 1.5)$ |
| $\beta_U,\; \gamma_D,\; \gamma_N$ | $\mathcal{N}(0,\; 1)$ |
| $\gamma_T,\; \boldsymbol{\theta}$ | $\mathcal{N}(0,\; 0.5)$ |
| Family / lineage / host / tissue / site scales | $\mathrm{HalfNormal}(1)$ |
| Batch scale | $\mathrm{HalfNormal}(0.75)$ |
| Host × family interaction scale | $\mathrm{HalfNormal}(0.5)$ |

The $\mathcal{N}(-3, 1.5)$ intercept places most prior mass on marginal
detection rates between roughly 0.1% and 30%, which is the range published
viromes occupy. Sensitivity variants `tight` and `wide` halve and roughly
double the key scales; `wide` sets $\beta_U \sim \mathcal{N}(0, 2.5)$.

**Prior predictive check.** Detections are simulated under the priors alone,
before any data is seen. If the implied marginal detection rate falls outside
0.05%–35% the run warns: priors implying implausible virome prevalence are
not weakly informative, they are wrong.

### Model ladder

All members share the same eligible-observation set, so predictive
comparisons are well defined.

| Model | Terms added | Question it answers |
|---|---|---|
| M0 | Viral identity, depth, pool size, time, batch | What does sequencing effort alone predict? |
| M1 | + host species, tissue | Does sample composition explain it? |
| M2 | + site | Is habitat confounded with place? |
| M3 | + habitat, host × family | **Primary habitat comparison** |
| M4 | + ecological covariates | Does measured ecology explain the habitat term? |
| M5 | + host phylogenetic covariance | Does host relatedness explain host effects? |

M4 is fitted only when ecological covariates cover enough modelled cells, M5
only when a host phylogeny is supplied; an unmet requirement is recorded as a
skipped model rather than silently dropped. Models are compared by PSIS-LOO
[3,4], reported as $\widehat{\mathrm{elpd}}_{\mathrm{loo}}$ with its standard
error, pairwise differences with the standard error of the difference, and
Pareto-$\hat{k}$ warnings.

### Inference

PyMC with NUTS [1]: 4 chains, 1000 warmup and 1000 post-warmup draws,
`target_accept` $= 0.9$, seed 20250101. Varying effects use a non-centred
parameterization, $a_j = \mu + \sigma z_j$ with $z_j \sim \mathcal{N}(0,1)$,
which removes the funnel geometry that otherwise stalls the sampler at small
group counts.

Results are not released unless $\hat{R} \le 1.01$ for every parameter, bulk
and tail ESS $\ge 400$, divergent transitions $\le 0.5\%$ of draws, and
maximum-tree-depth hits $\le 5\%$, with $\hat{R}$ and ESS on the split-chain
rank-normalized definitions of Vehtari et al. [2].

A gate that a run passes is not by itself evidence that the reported interval
is stable, so where a contrast's interval sat near zero we refitted it across
a grid of chain lengths and sampler seeds rather than trusting one run.
`scripts/draw_sensitivity.py` takes a deposit's primary model, refits it at
each requested number of post-warmup draws under each requested seed, and
writes one row per fit — the standardized difference, its interval, whether
that interval excludes zero, and every convergence diagnostic — to
`draw_sensitivity.parquet` beside the deposit's other Bayesian artifacts.
Nothing in the figure or the text is written from a single fit where this
table exists; the sweep is what Figure 5d plots.

### The estimand, and how it is computed

The target is **the difference in average lineage-level detection probability
between habitats, standardized to one common sampling distribution** — not a
model coefficient. Writing $\mathcal{R}$ for a reference population of library
profiles, restricted to host species observed in both habitats and crossed
with every modelled lineage,

$$
\overline{p}(U=u) \;=\; \frac{1}{|\mathcal{R}|}
\sum_{(l,v) \in \mathcal{R}}
\mathrm{logit}^{-1}\!\big(\eta_{lv} \,\big|\, U_l = u,\;
g_{r} = g^{\star},\; s_{\mathrm{batch}} = s^{\star}\big)
$$

$$\Delta \;=\; \overline{p}(U=1) \;-\; \overline{p}(U=0)$$

evaluated at every posterior draw, so $\Delta$ has a full posterior rather
than a point value with a delta-method interval. Tissue, depth, pool size,
time and ecology are held at their observed values. The site and batch terms
are drawn fresh from their estimated population distributions
($g^{\star}, s^{\star}$, the `__new_site__` and `__new_batch__` levels), and
**the same draws are used for both arms**, so the contrast is paired and the
site variance does not inflate it.

We report $\Delta$ with its posterior mean, median and 95% highest-density
interval; $\beta_U$ on the log-odds scale; the odds ratio; and
$p_{\mathrm{dir}} = \max\{\Pr(\Delta>0),\, \Pr(\Delta<0)\}$, the probability
of direction [7]. This is a g-computation / standardization estimator in the
sense of Robins [5] and Hernán and Robins [6].

**It is an observational association, not a causal effect of urbanisation.**
Habitat is not randomized, sites are not interchangeable, and the
standardization removes only measured and modelled differences in sampling.
That sentence is attached to every artifact the contrast produces.

### Gates, and the margin by which one fails

Seven gates run before any model is fitted: G1 identifiers, G2 biological
structure, G3 detection validity, G4 exposure, G5 host overlap, G6 sample
dependence, G7 viral classification. A critical failure stops the primary
model; the thresholds live in `config/qc_gates.yaml` so a reviewer can see
and change them, and none was moved in this work.

Each gate compares a metric $m$ against a declared bound $m_0$ in a stated
direction, and reports not only pass or fail but the **relative margin**

$$
\delta \;=\;
\begin{cases}
\dfrac{\max(0,\; m_0 - m)}{\lVert m_0 \rVert}, & \text{lower bound } (m \ge m_0)\\[2ex]
\dfrac{\max(0,\; m - m_0)}{\lVert m_0 \rVert}, & \text{upper bound } (m \le m_0)
\end{cases}
\qquad
\lVert m_0 \rVert =
\begin{cases}
|m_0|, & m_0 \neq 0\\
1, & m_0 = 0
\end{cases}
$$

so that a gate missed by a point is distinguishable from one missed by half.
The denominator is guarded because one declared bound is exactly zero (G1
tolerates no orphan detections), where a relative margin is undefined and the
absolute shortfall is the meaningful quantity.
Where a gate fails on several criteria, the binding margin is
$\arg\max_j \delta_j$. Gate G5, the one that stops He 2022, is the fraction
of habitat-classified libraries belonging to host species sampled at both
poles with at least two libraries each,

$$
m_{\mathrm{G5}} = \frac{\#\{l : h(l) \in \mathcal{S}\}}
{\#\{l : U_l \text{ is classified}\}},
\qquad
\mathcal{S} = \{h : n_{h,1} \ge 2 \;\wedge\; n_{h,0} \ge 2\},
$$

with floor $m_0 = 0.30$. It asks whether the contrast is within-species at
all, and a deposit that fails it is comparing different animals, not the same
animals in different places.

### Contrast declaration

The project's target estimand is settlement versus wild. A deposit that
cannot reach it must declare its own nearest estimable pair in
`config/viral_filters.yaml`; an undeclared dataset is an error, never a
silent fallback. The declared pair and its rationale are carried into every
run record, and gates G4 and G5 are evaluated against *that* pair rather than
against a hard-coded one.

### Sensitivity

Across prior variants (`regularizing`, `tight`, `wide`), lineage resolutions
(`lineage`, `family`, `strict`) and sample restrictions (`overlap_only`,
`no_pools`, `drop_rare_lineages`, `depth_matched`). A restriction leaving too
few cells, or only one habitat, is reported as `not_estimable` rather than as
a null result.

### A separate stratum-level model

One further deposit (Sun et al. [13], Shandong) publishes counts by habitat
stratum rather than by library, and is fitted separately. For pathogen $q$
in habitat stratum $u$, with $N_{qu}$ animals screened and $K_{qu}$ positive,

$$K_{qu} \sim \mathrm{Binomial}(N_{qu},\; \pi_{qu}), \qquad
\mathrm{logit}(\pi_{qu}) = \alpha_q + \beta_u, \quad \beta_{u_0} \equiv 0$$

with $\alpha_q = \mu + \sigma z_q$, $z_q \sim \mathcal{N}(0,1)$,
$\mu \sim \mathcal{N}(0, 1.5)$, $\sigma \sim \mathrm{HalfNormal}(1)$ and
$\beta_u \sim \mathcal{N}(0, 1.5)$; two of its seven pathogens have no
positives anywhere, and an unpooled intercept for those is unidentified. The
contrast is standardized over the pathogen panel exactly as $\Delta$ is over
$\mathcal{R}$. **The unit is an animal screened for a pathogen, not a library
screened for a lineage.** The two estimands have different denominators and
only look alike written down; these rows are never pooled with the
library-level likelihood.

### Predictive checking and held-out validation

Two checks are specified, both of which can fail. Posterior predictive checks
compare the observed detection rate, its distribution across libraries and
across lineages, against replicated datasets drawn from the fitted posterior.
Held-out cross-validation leaves out whole sites, and where a deposit has too
few sites, whole regions; grouping by site rather than by cell is the point,
since cells within a site are not independent and a cell-wise fold would
report a generalization the design does not support.

The rule that makes the held-out score honest: when a site is held out, its
varying intercept is **integrated over its estimated population
distribution**, not estimated from the held-out observations. Estimating it
from the data being predicted would leak the answer and overstate
generalization. Scores reported are the log predictive density, the Brier
score and the area under the ROC curve, each computed from posterior draws
rather than from a point estimate.

### Cross-host connectivity

For host species $i$ and $j$ in habitat $u$, expected co-detection is

$$C_{ij}^{(u)} = \sum_{v \in \mathcal{V}} p_{iv}^{(u)} p_{jv}^{(u)}$$

with the probabilities predicted for one common hypothetical sampling design
— the same tissue, depth, pool size and collection time, at a new site and a
new sequencing batch — so that a difference between species is not a
difference in how they were sampled. Uncertainty is propagated by computing
$C_{ij}^{(u)}$ on each posterior draw, and a permutation null is obtained by
shuffling host labels within habitat.

This quantity is the expected number of lineages that two hypothetical
libraries, one from each species, would both be positive for under the fitted
model. **It is not a transmission rate, a contact rate, or evidence of
host-to-host spillover.** Two species can share expected detections because
they share an environment, a diet, a sequencing batch, or a common viral
family. Every artifact this stage writes carries that statement.

### The evolutionary subworkflow, and why it produced nothing

The specification includes an evolutionary arm, and reporting it accurately
means reporting that it did not run.

Its design is as follows. Lineages with at least eight sequences of at least
300 nt in a focal family are carried into phylogenetics; sequences are
aligned with MAFFT, codon-aware where coding, and an alignment retaining
fewer than 300 well-covered columns is excluded. Recombination is screened
with GARD, because a single-tree selection test is invalid under
recombination. Trees are inferred with IQ-TREE 2 under ModelFinder Plus with
1,000 ultrafast bootstrap replicates. A lineage then passes a selection
eligibility gate requiring at least 10 sequences, at least 100 codons, mean
uncorrected pairwise divergence between 0.01 and 0.60 — below it there is too
little signal, above it the alignment is likely saturated — and no detected
recombination. Selection is tested with FEL (pervasive site-wise), MEME
(episodic site-wise) and BUSTED (gene-wide episodic), with Holm correction at
$p = 0.05$; aBSREL is specified but disabled.

Before any of those tests runs, a prespecified feasibility audit is
evaluated and written to disk. **Path A** requires at least eight lineages
that clear the eligibility gate *and* are detected in at least two resolved
host species each; a cross-host evolutionary comparison is undefined for a
single host. Anything less is **Path B**, and the configured response to Path
B is `withhold_selection`: no selection numbers are produced at all, rather
than numbers carrying a caveat. The audit is evaluated from counts, before
any selection result exists, so that the decision about what this run is
entitled to report cannot be made after seeing what the tests returned.

None of this executed on any deposit analysed here. No deposit in the
registry publishes viral sequences alongside the library-level habitat and
host assignment the rest of the design requires, so the subworkflow's
entry condition was never met and its recorded status is `not_run` with the
reason "no viral sequence file was supplied". **No selection inference is
reported in this paper, and none should be read into it.** We describe the
subworkflow because an unexercised arm of a pre-specified design is a
limitation that belongs in Methods rather than a feature that belongs in a
figure, and because the condition it failed is the same Constraint 2 that
governs everything else here: the sequences and the screening frame are
deposited separately, by different conventions, and joining them is not
possible from what is public.

Its control flow is nonetheless tested end to end against a harness standing
in for MAFFT, IQ-TREE and HyPhy, which is how we know that a missing tool is
recorded rather than worked around, that an excluded lineage yields no
selection rows, and that Path B withholds every number even when lineages
clear the gate. Those tests exercise the pipeline, not the inference; they
are not evidence that any selection result would be correct, only that no
selection result can appear without the audit having licensed it.

### Synthetic deposits, and what they are and are not for

The finding below is that no deposit supports the target contrast. That raises
a question the deposits cannot answer — what would one have to look like? —
and the only way to answer it is to generate deposits whose truth is known.

We therefore run the generative model forwards. A synthetic deposit is drawn
from the likelihood above at stated parameter values, so every quantity the
analysis estimates is set by hand before fitting. The parameters are kept in
two groups, because they carry different authority. **Design parameters** are
what a depositor controls: libraries per arm, how many host species and what
fraction of libraries fall in a species sampled on both sides, sites,
batches, sequencing depth per arm, and the fraction of the library × lineage
grid actually screened. Conclusions about these are recommendations, and they
are what we vary. **Generative parameters** are what nature supplies: the
baseline detection rate $\mu$, the habitat effect $\beta_U$, the depth
coefficient, and the scales $\sigma_{\text{lineage}}$, $\sigma_{\text{host}}$,
$\sigma_{\text{site}}$, $\sigma_{\text{batch}}$. These are assumptions, and
results are reported across a range of $\beta_U$ rather than at one value.
All are recorded in `config/simulation.yaml` with the reasoning for each.

Two properties matter for honesty. The ground truth is the **estimand**, not
the coefficient: it is computed by the same g-computation given above, applied
to the parameters that generated the data, because
$\mathrm{logit}^{-1}(\mu + \beta_U) - \mathrm{logit}^{-1}(\mu)$ is not the
quantity the analysis targets once random effects are present. And the
three-state response is preserved — an unscreened synthetic cell is returned
as missing, never as a zero — with an option for screening to depend on depth,
since in practice it does.

Two studies are run. The first fits deposits generated at a known effect and
asks whether the posterior recovers it; this checks the estimator, and without
it nothing else here means anything. The second sweeps the design parameters
and records how often the analysis would detect an effect of a stated size and
how often the gates would permit it to be reported, scoring each synthetic
deposit by the same G4 and G5 thresholds used on the real ones.

**What these runs are not.** No synthetic library, cell or arm is used to
supply something a real deposit lacks, and no quantity derived from them is an
estimate of a real habitat effect. Filling the missing greenspace or
settlement arm with simulated libraries would produce exactly the number this
study exists to withhold, and a gated pipeline whose headline result came from
its own generator would refute itself. Synthetic artifacts are written only
under `results/simulation/`, every row carries a `synthetic` flag, identifiers
are prefixed so they cannot be mistaken for real ones, and a test fails if a
synthetic column ever appears beside a real deposit's results.

### Reproducibility, and what each run records

Every stage writes a run record naming its inputs, the configuration it
resolved, the software versions, the random seed, the wall time, and every
warning it raised. A stage that cannot do its work writes a record with a
status of `not_run` and a stated reason rather than omitting its outputs
silently; the evolutionary subworkflow's record is the example in this paper.
Analyses that would require an absent external tool are excluded and recorded
as excluded, never approximated by a substitute method.

Figures are drawn from tables written beside them, and every quantity stated
in this manuscript is checked against those tables programmatically rather
than transcribed by hand. That check is what caught the one stale number in
this paper's own history: a longer simulation run completed after a shorter
one's figure had been written into the text, and the two disagreed. The
design-analysis driver now refuses to replace a run made with a different
replicate count unless told to.

The pipeline is a Python package with a single command-line entry point whose
stages are `simulate`, `acquire`, `harmonize`, `qc`, `matrix`, `bayesian`,
`connectivity`, `evolution`, `validate`, `design` and `report`; each is
runnable alone and each writes its own record. Standard output carries JSON
only and progress goes to standard error, so a stage can be composed into a
workflow without parsing prose. The test suite covers the gates, the
three-state construction, each deposit builder, the contrast guard, the
estimand, the simulation and the evolutionary control flow.

## Results

### Neither deposit holds the target contrast

Two deposits reached the modelling stage (Table 1). He et al. [8] sampled
game animals across China; its habitat axis, read from the `Living condition`
column, is **captivity** — breeding farms against wild-caught animals — and
it contains no settlement arm. Xiang et al. [9] sampled rodents in Wuhan and
Shenzhen; its axis is **urbanisation**, and it contains no wild arm. The
nearest estimable contrast in each was therefore declared per dataset:
agricultural versus wild for He, settlement versus greenspace for Xiang.

These two contrasts are not interchangeable with one another, and neither is
a substitute for the target estimand. We report them side by side because a
one-deposit presentation would read as a study of one system rather than as
the feasibility comparison this is.

**Table 1.** The two modelled deposits, as harmonized.

| | He et al. 2022 | Xiang et al. 2026 |
|---|---|---|
| Declared contrast | agricultural vs wild | settlement vs greenspace |
| What it compares | captivity | urbanisation |
| Libraries modelled | 206 (175 / 31) | 37 (30 / 7) |
| Cells modelled | 10,094 | 703 |
| Viral lineage units | 49 | 19 |
| Host species | 18 | 3 |
| Sequencing batches | 1 | 6 |
| Raw detection rate | 0.0187 | 0.1010 |
| QC verdict | **STOP** (G5) | **STOP** (G4) |

### Both deposits fail a critical gate, for different reasons

He fails G5 (overlap): only 29.1% of habitat-classified libraries belong to
host species sampled at both poles, against a floor of 30% — a one-point
miss, but one that means its habitat contrast rests substantially on
differences between host species rather than within them. Only *Erinaceus
amurensis* and *Hystrix brachyura* appear on both sides. He also warns on G6,
having no sequencing batch variable at all, so a batch coinciding with
habitat could not be separated from a habitat effect.

Xiang fails G4 (exposure) on two counts: 7 greenspace libraries against a
floor of 15, and 66.2% of libraries carrying a classified habitat against a
floor of 70%. This is not a near miss. Xiang does, however, clear G5
comfortably — *Rattus norvegicus* and *R. tanezumi* carry 95.6% of its
libraries — so its contrast is genuinely within-species where He's is not.
The two deposits fail in complementary ways, and no combination of them
repairs either: they measure different exposures.

### Neither contrast is distinguishable from zero

Fitted under `--despite-gates`, the standardized differences are:

| Deposit | Exposed | Reference | Difference (95% HDI) | p_direction | Odds ratio (95% HDI) |
|---|---|---|---|---|---|
| He 2022 | 0.0222 (0.0177–0.0270) | 0.0177 (0.0074–0.0294) | **0.0045 (−0.0082, 0.0157)** | 0.782 | 1.45 (0.55, 2.59) |
| Xiang 2026 | 0.1236 (0.0716–0.1889) | 0.0646 (0.0192–0.1186) | **0.0590 (−0.0120, 0.1268)** | 0.954 | 3.38 (0.50, 7.60) |

Both intervals contain zero. The Xiang point estimate is roughly thirteen
times He's, and its interval is roughly ten times wider; with 37 libraries
and 703 cells, the data constrain the answer weakly enough that a
three-and-a-half-fold odds ratio and no effect at all are both comfortably
supported.

### The larger deposit could not have detected its own estimate

A null result is a statement about a design as much as about the world, and
the two are worth separating before either interval is interpreted. We
therefore generated synthetic deposits at He's exact shape — 206 libraries,
49 lineages, 18 hosts, 10,094 cells, 60% host overlap and, generously,
complete screening — at three known habitat effects, and fitted each with the
same model and priors (40 replicates per effect).

| True $\beta_U$ | True $\Delta$ | Posterior mean | Bias | 95% interval coverage | Excludes zero |
|---|---|---|---|---|---|
| 0.00 | 0.00000 | −0.036 | −0.036 | 95% | 5% (1–17%) |
| 0.35 | 0.00573 | 0.317 | −0.033 | 95% | **25% (14–40%)** |
| 0.70 | 0.01352 | 0.673 | −0.027 | 95% | 95% (83–99%) |

The estimator behaves. Coverage is 95% at all three effects against a
nominal 95%, the bias is under 0.04 on the logit and runs toward zero, as the
regularizing prior on $\beta_U$ implies it should, and at a true effect of
exactly zero the interval excludes zero 5% of the time. Nothing in the pipeline is
manufacturing effects, which is the precondition for reading anything else
reported here.

The middle row is the finding. He's own fitted odds ratio of 1.45 corresponds
to $\beta_U \approx 0.37$, essentially the simulated 0.35. At that effect,
in a deposit of He's size and composition, this analysis excludes zero in
**25% of replicates** (95% interval 14–40%). The effect would have to be
twice as large on the logit before the design found it reliably: at
$\beta_U = 0.70$ the same deposit excludes zero 95% of the time.

This changes what the preceding table means. He's interval is not evidence
that habitat does not matter; it is what an adequately analysed but
underpowered study produces when a moderate effect is present. We are not
reporting that we failed to detect an effect. We are reporting that a deposit
of this size could not have detected the effect it itself estimates, and that
this was knowable before the model was fitted. Xiang, with 37 libraries
against He's 206, is further from that threshold, not closer.

### What a deposit would have to look like

The recovery study fixes He's shape and varies the effect. The complementary
question is what shape would work, so we swept library count and host overlap
at the same three effects: 15, 30, 60 and 120 libraries per arm crossed with
host overlap targeted at 29% (He's realised value), 50% and 80%, 32
replicates per cell, 1,152 fits in all. Overlap is targeted rather than set,
and the realised means are 20%, 41% and 74%; gate G5's 30% floor passes 12%,
84% and 100% of deposits in the three bands, which is the gate behaving as
specified rather than a nuisance.

Proportion of replicates whose interval excludes zero:

| Libraries per arm | Overlap 29% | Overlap 50% | Overlap 80% |
|---|---|---|---|
| **effect 0.00** | | | |
| 15 | 6% | 3% | 3% |
| 30 | 3% | 6% | 3% |
| 60 | 6% | 6% | 0% |
| 120 | 9% | 0% | 6% |
| **effect 0.35** | | | |
| 15 | 3% | 0% | 3% |
| 30 | 12% | 3% | 3% |
| 60 | 9% | 22% | 25% |
| 120 | 31% | 25% | **34%** |
| **effect 0.70** | | | |
| 15 | 3% | 3% | 6% |
| 30 | 19% | 25% | 31% |
| 60 | 38% | 44% | **75%** |
| 120 | 62% | 78% | **91%** |

Three things follow. First, the false-positive rate is controlled across the
whole grid: at a true effect of zero no cell exceeds 9%, and every Wilson
interval covers 5%. An earlier sweep at 8 replicates appeared to show
inflation at low overlap; it did not survive replication, and we record that
here because it is the kind of pattern a small simulation invents.

Second, library count dominates and host overlap modifies it. At an effect of
0.70 the move from 60 to 120 libraries per arm is worth more than any move in
overlap, but at 120 libraries the three overlap bands separate cleanly —
62%, 78%, 91% — so overlap is not free. This is the design meaning of gate
G5: without shared hosts the habitat contrast is partly a contrast between
host sets, and the deposit pays for it in width.

Third, and least comfortable, **no cell in this grid reaches 80% power at an
effect the size of He's own**. The best, 120 libraries per arm at 80%
overlap — 240 libraries, more than He deposited — excludes zero in 34% of
replicates (20–52%). Adequate power at that effect needs a deposit larger
than anything in this grid, or more lineages screened per library, or both.
Eighty percent power is reachable at twice the effect, and there the
requirement is concrete: roughly 120 libraries per arm at high host overlap,
or 60 if the overlap is high and one accepts 75%.

We state this plainly because it is the most useful number in the paper for
anyone designing the next deposit, and because it is a number no reanalysis
of existing deposits could have produced. Figure S2 plots the grid.

### The one apparent positive was a sampler artefact

One ad hoc fit of the Xiang contrast at 500 post-warmup draws excluded zero:
0.0600 (0.0008, 0.1249). It is the single result in this project that would
have been publishable had we stopped checking, so we refitted the same
contrast systematically over a grid of chain lengths and sampler seeds
(`scripts/draw_sensitivity.py`): 250, 500, 1,000 and 2,000 post-warmup draws
per chain, four chains, six seeds each, 24 fits in all.

**None of the 24 fits excludes zero**, the six at 500 draws included
(Figure 5d). The posterior mean lies between 0.0580 and 0.0621 in every one
of them, a spread of 0.004 across a sixteenfold range of chain length, while
the lower bound of the 95% interval ranges from −0.0154 to −0.0012 and is
negative throughout; at 500 draws it averages −0.0087 against the +0.0008 of
the fit we first obtained.
The convergence gates separate the grid cleanly: no fit at 250 draws passes,
three of six pass at 500, and all six pass at 1,000 and at 2,000.

The exclusion was therefore a property of one unconverged sampler run and not
of the data, and it was not even a reliable property of that chain length.
What a longer chain buys here is a resolved tail, not a different estimate:
the quantity being estimated never moved.

A second near-positive survives and should be read the same way. Among the
prior variants, Xiang's **wide** prior (habitat coefficient σ = 2.5) yields
0.0840 (0.0041, 0.1629), p_direction 0.984 — the one row across both deposits
whose interval excludes zero. An effect that appears only under the weakest
shrinkage is a statement about the prior, not about the data.

### Nothing available explains the estimates away, and nothing rescues them

Every restriction that could be fitted leaves both estimates crossing zero
(Figure 4). Restricting to host species present at both poles — the
restriction that answers He's G5 failure directly — moves neither estimate
materially (He 0.0065, Xiang 0.0583). Depth-matching does not change the
picture, which matters for Xiang in a specific way: its higher-detection arm
is the **shallower** one (median effective depth 4.13 M in settlement against
13.79 M in greenspace), so the depth confound runs against the observed
direction rather than producing it. He's arms are comparable (18.07 M against
20.48 M).

One restriction could not be fitted at all. `no_pools` is **not estimable for
either deposit**: all 239 He libraries and all 68 Xiang libraries are pools,
so nothing remains. We report this in its own panel rather than letting the
fitted rows imply coverage they do not have.

### Model comparison separates place from habitat, for He only

For He, PSIS-LOO orders the ladder M3 (−794.59) ≫ M2 (−886.46) ≈ M1 (−886.82)
≫ M0 (−922.12). Host and tissue buy about 35 ELPD. **Site alone buys 0.4;
habitat plus host-by-family buys 91.9** (dse 12.7). The structure in these
data is therefore not simply geography. One M3 observation has Pareto k > 0.7
and the comparison should be read with that caveat. He's M2 also fails
convergence (R̂ 1.0122) and is not interpreted.

For Xiang, M3 (−182.10) and M0 (−184.45) differ by 2.35 against a dse of
2.20 — barely one standard error, not distinguishable. With 703 cells, the
habitat model does not demonstrably outperform an intercept.

### A third deposit has the missing arm, and one pathogen carries it

Sun et al. [13] report rodent pathogen screening across four habitat strata
in Shandong, 2012–2022, and is the only source located that publishes a
non-built arm with denominators. It is also the only one in which the third
state is printed by the authors: the *Francisella tularensis* cell in "other
habitats" is a dash meaning no testing was conducted, carried here as
`unassessable` and dropped rather than read as a zero. Every total the paper
prints reproduces from its per-habitat cells, so the transcription is checked
rather than trusted.

Fitted at its own grain (27 assessable cells, one dropped), settlement minus
non-built is **−0.0023 (95% HDI −0.0056 to −0.0000023)**, $p_{\mathrm{dir}}$
1.00, converged at $\hat{R} = 1.00$. It is the only contrast in this work
whose interval excludes zero — by $2.3 \times 10^{-6}$ — and the sign is
negative, meaning detection is *lower* in settlement, the opposite of the
urbanisation hypothesis.

The exclusion is entirely one pathogen. Dropping hantavirus gives
**+0.00016 (−0.00084 to +0.00123)**, $p_{\mathrm{dir}}$ 0.70. Hantavirus is
9.6% positive (38/394) in farmland and forest against 0 of 90 in urban
housing, and the field-dwelling *Apodemus agrarius* that carries HFRS in this
region is a known field reservoir. This is a statement about one reservoir's
habitat, not about urbanisation across pathogens (Figure S1).

Two limits keep it out of the main analysis. The grain is a habitat stratum,
not a library, so these rows cannot enter the likelihood of §Likelihood and
must never be pooled with He or Xiang. And the non-built arm is "farmland,
forestland, etc." as a single published bucket, so agricultural and wild are
not separable — the same loss as Xiang's mixed pools, arriving from a
different direction.

### A fourth deposit excludes zero, and pathogens found in one arm carry it

Guillebaud et al. [15] screened 750 rodents across urban, semi-urban and
rural trapping interfaces in Cambodia over a rainy and a dry season, for
three virus genera. Table 1 gives positives against a stated animal
denominator in every cell, and nine of its eighteen cells are a screened
zero. As with Sun, every total the paper prints independently — the
per-genus prevalences and the per-interface any-virus rates — reproduces
from the transcribed cells; the urban gap between the two reconciles at
exactly five co-infected animals.

Fitted at its own grain, with season in the model because the interfaces are
imbalanced across seasons in opposite directions, settlement minus non-built
is **+0.0439 (95% HDI +0.0265 to +0.0608)**, $p_{\mathrm{dir}}$ 1.00,
converged at $\hat{R} = 1.00$ with bulk and tail ESS above 3,000. Taken at
face value this is the clear positive urbanisation effect the literature
expects, and the only one in this work.

It does not survive the question Figure 2b asks of the library deposits.
Hantavirus was detected in 25 of 282 urban animals and in none of the 242
rural or 226 semi-urban ones; HEV-C in 14 of 282 urban and none elsewhere.
Arenavirus is the only genus present at both poles, and across them it is
flat: 7 of 282 in settlement (2.5%) against 5 of 242 in non-built (2.1%).
Restricted to it, the contrast is **−0.0036 (−0.0321 to +0.0231)**,
$p_{\mathrm{dir}}$ 0.60 — a null. Every variant that retains a genus seen in
only one arm excludes zero; the one variant confined to the genus seen in
both does not.

This is the same failure as He's, one level down. Gate G5 asks whether a
habitat contrast rests on host species present at both poles, because a
species seen at one pole can only contribute a between-species difference. A
genus seen at one pole can only contribute a between-genus difference, and
here two of three genera are in that position. Arenavirus is in fact highest
in the semi-urban arm (27 of 226, 11.9%), which is neither pole, so the
gradient is not even monotone in the one genus that can be compared.

Three limits travel with the deposit. The grain is a habitat stratum, so
these rows cannot enter the likelihood of §Likelihood and must never be
pooled with He or Xiang. The assay is targeted at three genera rather than
metatranscriptomic, so a negative cell means negative *for that genus* and
is silent about every other lineage — a narrower third state than the
library deposits provide. And the non-built arm is village and farmland
rather than wilderness, the same compression as Sun's single bucket.

### Model adequacy

Held-out calibration tracks the diagonal for He across five site-held-out
folds across ten bins (predicted 0.0022–0.0888 against observed
0.0030–0.0921). Xiang's held-out
performance is modest and honest about it: AUC 0.786, Brier 0.0744, mean
log-predictive density −0.2655 over 703 cells. Cross-validated scores answer
whether the model predicts detections at unseen locations; they do not
validate the causal reading of any habitat difference.

---

## Discussion

The result of this work is a measurement about the literature rather than
about viruses. Two deposits that are, by the standards of the field,
unusually complete — both publish explicit negatives, both publish
per-library metadata — still cannot answer whether proximity to human
settlement is associated with virus detection. One lacks a settlement arm,
the other a wild arm, and each independently fails a pre-specified gate on
the contrast it can form. A third, with the non-built arm the others lack,
publishes it only as an aggregate stratum.

Read as a One Health diagnosis rather than as three separate disappointments,
the pattern is consistent and specific. In every case the molecular layer is
adequate and the ecological layer is lost at the same joint: habitat is
recorded for the animal, and the sequencing unit is something else. Xiang's
libraries were pooled by species × origin × year, so the `Field` animals
survive in the pool composition but not as an arm. Xin's design placed its two
habitats at identical coordinates, so no spatial join can separate them and
the per-animal label was never published. Sun's farmland and forestland are
reported in one bucket. These are three different mechanisms producing one
failure: the exposure variable and the molecular measurement end up at
different levels of aggregation, and nothing downstream can put them back
together.

The contrast with environmental sampling is instructive precisely because the
molecular methods are the same. In the urban and peri-urban atlas [14] the
setting is attached to the sample because the sampling design made it so, and
the urban gradient therefore survives into every downstream analysis. Nothing
about metatranscriptomics forces the loss we document; what differs is whether
the exposure contrast was treated as a design variable at collection or as
descriptive metadata attached to an animal and later pooled away. We note that
such an atlas cannot substitute for the animal-host question — an environmental
sample has no host species, so the overlap condition that decides whether a
habitat contrast is within-species or between-species is not even defined for
it, and the estimand here is explicitly about animals. The point is narrower
and, we think, more useful: the design property that makes one tractable is
the one missing from the other, and it costs nothing at collection.

It is worth being precise about what would and would not fix this. **More
sequencing would not.** Neither failure is a power failure: He's G5 failure
is about which host species were sampled where, and Xiang's G4 failure is
about how many libraries carry a habitat label. **A different model would
not**, for the same reason. The binding constraints are two properties of
deposition:

1. **Publish habitat at the sequencing unit.** Xiang's 66.2% habitat coverage
   is not a sampling limitation; the labels exist per animal and are lost in
   pooling, because libraries were pooled by species × origin × year and
   habitat was never a pooling key. The most informative deposit we examined,
   Xin et al. [10], fails this completely: its design placed cages in two
   habitats at the *same* coordinates, so no spatial join can recover the
   label, and the per-animal label is simply not published. One table from
   those authors would make that dataset usable for the target estimand.

2. **Publish the screened panel, not just the hits.** A matrix of detections
   cannot distinguish absence from non-assessment. Both deposits here do
   better than that, and the difference is exactly what made them analysable
   at all.

We also note a design asymmetry worth stating plainly: habitat contrasts
drawn across host species are not the same quantity as contrasts within them.
He's data support the former much more than the latter. Reporting a single
habitat effect from such a design, without the overlap diagnostic, would
attribute to habitat what is substantially a difference between badgers and
porcupines.

**Limitations.** Every posterior here was produced by overriding a stop, and
none should be cited as an estimate of a habitat effect. He's effective depth
is approximated from SRA post-QC spot counts rather than reproducing the
authors' normalization. Xiang's detection matrix required a documented repair
— 12 all-zero libraries reconstructed from the authors' own statement that 56
of 68 libraries contained vertebrate-associated viruses — recorded in
`config/screening_candidates.yaml` and reproducible. The family-level
contrasts in Figure 3c are one habitat coefficient evaluated at each family's
baseline, not independent tests, and share a single p_direction. Posterior
predictive checks reproduce data the models were fitted to and are the
weakest evidence in the set.

### What a unified framework has to do

Calls for integration across the One Health domains usually ask for a model
that spans them. Our experience is that the model is not the scarce part. The
hierarchical structure needed to carry habitat, host, lineage, site, batch and
depth in one likelihood is standard, and it fitted and converged on every
deposit we gave it. What was scarce was any dataset whose metadata could be
joined to its own sequencing output at a common unit.

That suggests a different division of labour than the one usually proposed. A
unifying framework for systems virology is more useful as a *specification
with a refusal* than as a larger model: a statement of the estimand, the
three-state response that makes a detection probability well defined, and a
set of conditions checked before fitting, each reporting how far the data are
from meeting it. The gates here are one instance. Their value in this study
was not that they screened out bad data — it was that they said *where* each
deposit broke, in units a depositor can act on: 29% against a 30% floor, 7
libraries against 15, 66.2% labelled against 70%. A reviewer or a data
generator can read those numbers and know what to change.

We would make two concrete asks of the field, both cheap at deposition and
impossible afterwards. **Publish habitat at the sequencing unit**, not only at
the animal, and where pooling is unavoidable, make habitat a pooling key so
the arms survive it. **Publish the screened panel alongside the hits**, so
that an unobserved cell can be told from an untested one. Sun et al. show the
second is already achievable in a surveillance table: their single dash
meaning "no testing was conducted" is, in our registry of twenty candidate
datasets, the only place an author printed the third state themselves.

**Conclusion.** The honest summary of four deposits, eight model fits and
twenty-five sensitivity variants is that we do not know whether virus
detection differs by habitat, and that the deposits available cannot tell us.
Three contrasts excluded zero and none survives its own restriction. Sun's
did so on the strength of a single pathogen whose field reservoir is well
described. Guillebaud's — the only positive one, and the only result here
that points the way the literature expects — did so on the strength of two
genera detected in the urban arm and in no other; restricted to the one
genus present at both poles it is a null. Xiang's excluded zero only because
the sampler had not converged. That the same structural failure appears in a
library deposit as a host-overlap failure and in a stratum deposit as a
pathogen-overlap failure is the paper's point arriving twice by different
routes. The nulls are not evidence of
absence either: at the larger deposit's own shape and its own estimated
effect, this analysis recovers that effect in a quarter of replicates, so what we
have are underpowered designs rather than informative negatives. We think
this is worth publishing,
because the alternative — overriding one gate, reporting 0.0590 with
p_direction 0.954 and framing it as suggestive evidence for an urbanisation
effect — was available at every step and would have been wrong. Bridging
viral ecology and human health will take better-joined data before it takes
better models, and the gap is measurable today.

---

## Figures

The figures are one set covering all four deposits, not one set per deposit.
Every panel that a deposit has a value for shows it, and a panel a deposit
cannot populate names that deposit rather than dropping it silently: Sun's
and Guillebaud's are tables of habitat strata, so they have no library-level
sampling structure, no model ladder and no held-out folds, and they appear in
the panels built on the contrast and its sensitivity. Counts in the figures are computed from the
artifacts rather than written into the captions, so a figure cannot assert
"neither deposit" while showing three.

**Figure 1 — The result.**
(a) Standardized habitat contrasts for all four deposits against zero. He,
agricultural minus wild: 0.0045 (95% HDI −0.0082, 0.0157), p_direction 0.782.
Xiang, settlement minus greenspace: 0.0590 (−0.0120, 0.1268), p_direction
0.954. Sun, settlement minus non-built: −0.0023 (−0.0056, −0.0000),
p_direction 1.00. Guillebaud, settlement minus non-built: 0.0439 (0.0265,
0.0608), p_direction 1.00. The two library-level intervals include zero,
marked by the shaded band; the two stratum deposits exclude it, in opposite
directions, and each is undone by its own restriction — Sun's by dropping
one pathogen, Guillebaud's by keeping only the genus present at both poles.
The effects differ by about two orders of magnitude, so on the shared linear
axis Sun's interval is narrow enough to read from its printed value rather
than its width, which the panel says. (b) The seven quality gates against the two
deposits that face them. Each failing cell carries the value it reached and
the bound it had to clear: He misses G5 by one point (29% against a 30%
floor), Xiang misses G4 by half (7 libraries against 15). One red cell stops
the primary model, so the estimates in (a) exist only under
`--despite-gates`. Sun's deposit is a published table and does not pass
through the gates at all, which the footnote states. (c) Libraries by habitat
level against the target estimand: He holds agricultural (175) and wild (31),
Xiang settlement (30) and greenspace (7). No deposit holds both arms of
settlement versus wild. Sun and Guillebaud are named as absent from this
panel, having strata rather than libraries. (d) Cells surviving each harmonization step. He goes
from 24,378 source cells across 239 libraries to 20,188 assessable cells
across 206; Xiang from 2,380 across 68 to 1,575 across 45, and to 703 across
37 at lineage resolution. Habitat labelling is the lossy step in both.

**Figure 2 — Is the comparison admissible?** Sun's deposit is named in every
caption rather than dropped: as a table of habitat strata it has no libraries,
so it can populate no panel here.
(a) Site geography for every deposit that published coordinates. Xiang's 68
sites are plotted; He publishes 239 sites with no usable longitude or
latitude, which the panel states. (b) The quantity gate G5 tests: the share of
each deposit's habitat-classified libraries belonging to host species present
at both poles with at least two libraries each, against the 30% floor. He
29.1% over two species (*Erinaceus amurensis*, *Hystrix brachyura*) — a fail;
Xiang 95.6% over two (*Rattus norvegicus*, *R. tanezumi*) — a pass. He's
contrast is therefore substantially between species, Xiang's is not. The
panel reads these from the gate's own stored metrics, so it cannot disagree
with the gate it illustrates; per-species counts are in the source tables.
(c) Effective sequencing depth at each deposit's two poles. He: agricultural
18.07 M, wild 20.48 M. Xiang: settlement 4.13 M against greenspace 13.79 M —
the higher-detection arm is the shallower one, so depth cannot be generating
the observed direction. (d) The exclusion waterfall for both deposits on a
shared log axis, source records through to assessable cells, with libraries
bracketed.

**Figure 3 — How the estimate is built.**
(a) Unadjusted per-library detection rates at each deposit's own poles.
(b) The estimand itself: each deposit's posterior for its standardized
habitat difference after g-computation to a common reference population at a
new site and a new sequencing batch. All three deposits appear, Sun included,
because the difference is the one posterior every deposit has; mass on both
sides of zero is an interval that contains it. (c) The standardized contrast
overall, in bold, then re-expressed per viral family, grouped and ruled by
deposit. Family rows are one habitat coefficient evaluated at each family's
baseline, not independent tests; they share a p_direction with their overall
row (0.782 for He, 0.954 for Xiang). (d) The model ladder by PSIS-LOO, each
deposit scored against its own best rung, because ELPD is on a different
scale for each and a shared axis would invite a comparison that means
nothing. He: M0 −922.12, M1 −886.82, M2 −886.46, M3 −794.59; site alone buys
0.4 ELPD, habitat plus host-by-family buys 91.9. Xiang: M0 −184.45, M3
−182.10, a difference of 2.35 against dse 2.20 — not distinguishable.

**Figure 4 — What could explain it away?**
(a) Every prior variant and restriction that could be fitted, in all four
deposits: 23 rows over 4 deposits, grouped and coloured by deposit
and separated by a rule. Each deposit is drawn against its own habitat poles,
so rows are comparable within a colour and not across one. Among the
library-level deposits all rows cross zero except Xiang's wide-prior variant
(0.0840, 0.0041–0.1629), which is a statement about the prior rather than the
data. Four of Sun's five rows sit left of zero and all four exclude it; the
exception is the one that drops hantavirus, which crosses zero from the other
side (+0.000162, −0.000843 to +0.001233). That single row is why Sun's
exclusion is attributed to one pathogen rather than to habitat. Guillebaud's
six rows show the same shape more starkly: five of them sit right of zero and
exclude it, and the sixth — the contrast restricted to arenavirus, the one
genus detected at both poles — is −0.0036 (−0.0321, +0.0231) and crosses it.
Hantavirus and HEV-C appear in that deposit's settlement arm and in no other,
so they can contribute only a between-genus difference to a habitat
contrast. (b) Overlap-only, the
restriction that answers Figure 2b: He 0.0065 (−0.0087, 0.0202) over 4,851
cells; Xiang 0.0583 (−0.0098, 0.1248) over 684 cells. Restricting to shared
host species moves neither estimate materially. (c) Depth-matched: He 0.0057
over 9,604 cells, Xiang 0.0706 over 304. Not explained by sequencing effort.
(d) What could not be run: `no_pools` is not estimable for either deposit,
since all 239 He and all 68 Xiang libraries are pools. Shown in its own panel
so the rows above are not read as covering it.

**Figure 5 — Is the model itself trustworthy?**
(a) Convergence at the configured settings, every model of every deposit:
8 fits, grouped by deposit. He M0, M1 and M3 pass; He M2 fails on R̂
1.0122 against the 1.01 threshold despite clearing ESS, and is drawn in the
failure colour. Xiang M0 and M3 pass, Sun's single stratum model passes
at R̂ 1.0000, and Guillebaud's passes at R̂ 1.0000 with bulk and tail ESS
above 3,000 — but only after refitting at 4,000 draws and target_accept 0.97.
At the Shandong settings it returned R̂ 1.02 and a tail ESS of 69 and failed
these gates, which is recorded in `scripts/analyze_cambodia.py`. Bar colour is pass or fail; the label colour is the deposit. (b) Held-out calibration
across five site-held-out folds for He, in ten bins: predicted
0.0022–0.0888 against observed 0.0030–0.0921. (c) Posterior predictive check — the weakest claim in
the set, since it reproduces data the model was fitted to. (d) The Xiang
contrast refitted at 250, 500, 1,000 and 2,000 post-warmup draws per chain,
four chains, six sampler seeds at each length, 24 fits. Every interval
crosses zero; hollow markers are the nine fits that fail the convergence
gates. Held-out performance per fold, which this panel replaces, is in the
source tables: He Brier 0.0151–0.0195, mean lpd −0.0722 to −0.0920, AUC
0.726–0.825; Xiang mean lpd −0.2655, Brier 0.0744, AUC 0.786.

**Supplementary Figure 1 — Cross-host connectivity.** Generated for both
library-level deposits. (a, b) The posterior matrix C(i,j) takes one deposit
per panel: it is a deposit's species against themselves, so no single heatmap
can hold more than one, and the colour scales are independent. (c) Observed
against the marginal null for both deposits together, on log axes — the
deposits differ about fiftyfold in level, and on linear axes He's 306 pairs
collapsed into the corner. All 306 He pairs sit above the null, at a median
3.5×; all 6 Xiang pairs sit above it at a median 1.0×, which is to say barely.
A null that removes the host × family term is not a null of no transmission,
and nothing in the panel measures transmission. (d) Connectivity against host
relatedness is left uncomputed: no host phylogeny was supplied. With two to
three host species per deposit after the contrast restriction the figure is
too thin to carry a conclusion, and is supplementary for that reason.

**Figure S1 — Shandong: a non-built arm, and what carries it.**
(a) Every pathogen × habitat cell with its denominator, as animals positive
(%) with 95% Wilson intervals; the untested cell is labelled rather than
plotted as zero. (b) The standardized settlement-minus-non-built contrast and
its sensitivity variants: the primary row excludes zero, and dropping
hantavirus returns it across zero. (c) Screening effort by stratum — urban
residential contributes 324 animal-screenings against rural residential's
5,284, so "settlement" here is village housing more than city blocks.
(d) Hantavirus alone, 38/394 in farmland and forest against 0/90 in urban
housing.

**Supplementary Figure 2 — Viral evolutionary structure.** Not generated.
Neither deposit provides sequence data through the current acquisition path,
so the subworkflow's entry condition was never met. The page states what the
figure would have answered, what is missing, and the three conditions that
would produce it: sequences deposited alongside library-level habitat and
host assignment, at least eight lineages clearing the eligibility gate in two
or more resolved host species each, and the external tools available to the
run. It is a placeholder that names its own requirements rather than an empty
panel.

---

## Data and code availability

All analysis code, gate thresholds, contrast declarations, priors and run
records are in the project repository, https://github.com/aglucaci/Sieve,
released under the MIT licence. The figure set is built in one pass over
every deposit,

```
sieve report --results-dir results/he2022_game_animals \
  --compare results/wuhan_shenzhen_megacities \
  --compare results/shandong_vector_surveillance \
  --out-dir results/report
```

and written to `results/report/`. `--compare` may be repeated once per
deposit; each panel draws every deposit that has a value for it.
Every figure is accompanied by the source tables it was drawn from,
under `results/report/tables/`, and every reported quantity is
checked against those tables programmatically rather than transcribed.

The four analysed deposits are public. **He et al. [8]**: supplementary
tables mmc1 and mmc2, with SRA RunInfo for PRJNA793740 and PRJNA795267
supplying the per-library depth the published RPM values do not carry.
**Xiang et al. [9]**: `OTUtable.xlsx` from the Figshare deposit, with the
12-library reconstruction documented and justified under `repair:` in
`config/screening_candidates.yaml`. **Sun et al. [13]**: Table 1 of the
published article, transcribed by `scripts/transcribe_shandong_table1.py`,
whose per-habitat cells reproduce every total the paper prints; a test
enforces that agreement. **Guillebaud et al. [15]**: Table 1, transcribed by
`scripts/transcribe_cambodia_table1.py` and fitted by
`scripts/analyze_cambodia.py`, which also writes that deposit's six
sensitivity variants. Its transcription is checked against the published
Overall column and against four numbers the abstract states independently;
a test enforces those too.

The registry of all twenty candidate datasets screened, including the
sixteen that did not reach a model and the recorded reason for each, is in
`config/screening_candidates.yaml`.

---

## References

1. Abril-Pla O, Andreani V, Carroll C, Dong L, Fonnesbeck CJ, Kochurov M,
   Kumar R, Lao J, Luhmann CC, Martin OA, Osthege M, Vieira R, Wiecki T,
   Zinkov R (2023). PyMC: a modern, and comprehensive probabilistic
   programming framework in Python. *PeerJ Computer Science* 9:e1516.
   doi:10.7717/peerj-cs.1516
2. Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner P-C (2021).
   Rank-normalization, folding, and localization: an improved R̂ for assessing
   convergence of MCMC. *Bayesian Analysis* 16(2):667–718.
3. Vehtari A, Gelman A, Gabry J (2017). Practical Bayesian model evaluation
   using leave-one-out cross-validation and WAIC. *Statistics and Computing*
   27:1413–1432.
4. Kumar R, Carroll C, Hartikainen A, Martin OA (2019). ArviZ: a unified
   library for exploratory analysis of Bayesian models in Python. *Journal of
   Open Source Software* 4(33):1143. doi:10.21105/joss.01143
5. Robins J (1986). A new approach to causal inference in mortality studies
   with a sustained exposure period — application to control of the healthy
   worker survivor effect. *Mathematical Modelling* 7(9–12):1393–1512.
   doi:10.1016/0270-0255(86)90088-6
6. Hernán MA, Robins JM (2020). *Causal Inference: What If.* Boca Raton:
   Chapman & Hall/CRC.
7. Makowski D, Ben-Shachar MS, Chen SHA, Lüdecke D (2019). Indices of effect
   existence and significance in the Bayesian framework. *Frontiers in
   Psychology* 10:2767. doi:10.3389/fpsyg.2019.02767
8. He W-T, Hou X, Zhao J, Sun J, He H, Si W, Wang J, Jiang Z, Yan Z, Xing G,
   Lu M, Suchard MA, Ji X, Gong W, He B, Li J, Lemey P, Guo D, Tu C, Holmes
   EC, Shi M, Su S (2022). Virome characterization of game animals in China
   reveals a spectrum of emerging pathogens. *Cell* 185(7):1117–1129.e8.
   doi:10.1016/j.cell.2022.02.014
9. Xiang Z-f, Wang H, Yang F, et al. (2026). Metatranscriptomics reveals
   urbanization-driven divergence in rodent viromes and zoonotic risks in
   Chinese megacities. *Communications Biology* 9:1030.
   doi:10.1038/s42003-026-10711-0
10. Xin G, Wang D, Zhang X, … Deng Z, Shi M (2025). Infectome analysis of
    small mammals in Southern China reveals pathogen ecology and emerging
    risks. *Nature Communications* 16:11299.
    doi:10.1038/s41467-025-66462-9
11. Polson NG, Scott JG, Windle J (2013). Bayesian inference for logistic
    models using Pólya-Gamma latent variables. *Journal of the American
    Statistical Association* 108(504):1339–1349.
12. Yu Y, Meng X-L (2011). To center or not to center: that is not the
    question — an ancillarity-sufficiency interweaving strategy (ASIS) for
    boosting MCMC efficiency. *Journal of Computational and Graphical
    Statistics* 20(3):531–570.
13. Sun Q, Liu Y, Han Y, Liu W, Cao X, Li B, Wang X (2024). Rodent ecology and
    etiological investigation in China: results from vector biology
    surveillance — Shandong Province, China, 2012–2022. *China CDC Weekly*
    6(36):911–917. doi:10.46234/ccdcw2024.193
14. Gao Z, Wu J, Lucaci AG, Ouyang J, Wang L, Ryon KA, Elhaik E, Probst AJ,
    Rodó X, Velavan TP, Chasapi A, Ouzounis CA, Oliveira M, Dias-Neto E,
    Osuolale O, Poulsen M, Meleshko D, Bhattacharyya M, Ugalde JA, Tull A,
    Rubins KH, Sierra MA, Tierney BT, Prithiviraj B, Sharma NK, Munteanu V,
    Mangul S, Kurt K, et al. (2026). Diversity and distinctive characteristics
    of the global RNA virome in urban and peri-urban environments. *Nature
    Communications* 17(1):6397. doi:10.1038/s41467-026-73605-z. Preprint 2025,
    doi:10.21203/rs.3.rs-6735172/v1

15. Guillebaud J, Nouhin J, Hul V, Hoem T, Yanneth N, Sim S, Khun L, Phalla
    Y, Ken S, Pum C, Lim R, Meng C, Chhel K, Nuon S, et al. (2026). Burden of
    rodent-borne viruses in rodents and zoonotic risk in humans in Cambodia:
    a descriptive and observational study. *Microbiology Spectrum*.
    doi:10.1128/spectrum.01394-25. Preprint 2025,
    doi:10.1101/2025.02.09.25321973. Table 1 was read from the preprint full
    text (PMC11844583); Europe PMC returns HTTP 500 for the published record
    (PMC12772294), and the two carry the same table.
