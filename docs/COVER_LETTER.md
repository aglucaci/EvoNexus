# Cover letter — draft

**To:** Topic Editors, *Bridging viral ecology and human health in the One Health era*
**Journal:** Frontiers in Virology, Systems Virology section
**Research Topic:** 77090 · Manuscript extension deadline 30 December 2026
**Suggested article type:** Original Research (alternatively Methods — see note below)

---

Dear Topic Editors,

We submit **"Can public viromes bridge viral ecology and human health? A
pre-specified, gated reanalysis of the settlement-versus-wild contrast"** for
consideration in this Research Topic.

Your call identifies the problem directly: research "remains fragmented across
environmental, animal, plant, and human health domains," and that gap "limits
our holistic understanding of viral emergence, cross-kingdom transmission, and
the eco-epidemiology of spillover events." This manuscript measures that
fragmentation rather than asserting it.

It also follows directly from our work on the global urban and peri-urban RNA
virome (*Nature Communications* 17:6397, 2026; preprint 2025), which assembled
2,922 metatranscriptomic samples across 102 cities and 31 countries into an
atlas spanning human-dense and peri-urban settings. That study could speak to
an urban gradient because the gradient was a sampling variable from the
outset. The present manuscript asks the same question one level up the
transmission chain — in animal hosts, where spillover risk is actually
realised — and finds that the public record there cannot support it, for
reasons we can name precisely.

We asked the simplest question at the ecology–health interface — do animals
living alongside people carry more detectable viruses than conspecifics in
unmodified habitat? — and specified the estimand before looking: the
difference in per-library detection probability between habitats, standardized
by g-computation to one common sampling population. We then built a pipeline
that refuses to estimate it unless the data can distinguish three states:
detected, screened-and-absent, and never screened at adequate depth. Seven
pre-specified gates test that and six further conditions before any model is
fitted.

Applied to every candidate deposit we could obtain, the result is a diagnosis
with coordinates. Three deposits reached a model. None could answer the
question, and each failed at the same joint for a different mechanical reason:
habitat was recorded for the animal while the sequencing unit was something
else — destroyed by pooling in one case, placed at identical coordinates by
design in another, reported as an aggregate bucket in a third. Where estimates
were produced by overriding a gate, none is distinguishable from zero; the one
contrast that does exclude zero rests entirely on a single pathogen with a
well-described field reservoir.

We think this fits the Topic in three ways:

- **Environmental reservoirs and spillover dynamics.** The manuscript gives a
  quantitative account of why the settlement/wild contrast — the contrast most
  often invoked in spillover framing — is not currently estimable from public
  data, and what specifically is missing.
- **Methodological advances in surveillance systems.** The gate framework is
  reusable and pre-specified. Its contribution is not that it screens out poor
  data but that it localises the break in units a data generator can act on
  (29% against a 30% floor; 7 libraries against 15), together with a
  three-state response that makes a detection probability well defined.
- **Interdisciplinary models combining field and laboratory data.** We report
  the hierarchical model in full, including the standardization that converts
  a coefficient into a population-level contrast, and we are explicit that the
  model was never the scarce component — joined metadata was.

We are aware this is, in part, a negative result, and we have not dressed it
otherwise. We report it because the alternative was available at every step:
override one gate, report a difference of 0.059 with a probability of
direction of 0.954, and call it suggestive of an urbanisation effect. That
would have been wrong, and we show why. If the Topic's aim is to bridge viral
ecology and human health, we believe it is worth establishing where the bridge
is currently out.

All code, configuration, gate thresholds and run records are public, and every
figure ships with the source table it was drawn from.

We have no competing interests to declare.

Yours sincerely,

Alexander G. Lucaci
Weill Cornell Medicine, New York, NY, USA
agl4001@med.cornell.edu

---

## Notes before sending — not part of the letter

1. **The solicitation's premise checks out.** The invitation's "your work on
   urban RNA viromes from 2025" is the Research Square preprint
   (10.21203/rs.3.rs-6735172/v1), now published as Gao et al., *Nature
   Communications* 17(1):6397 (2026), doi:10.1038/s41467-026-73605-z. It is
   cited as reference [14] in the manuscript — in the Introduction, for the
   design lesson, and in the Discussion, for the contrast between an exposure
   gradient captured as a sampling variable and one attached to an animal and
   pooled away. Confirm the author-list abbreviation and whether you want the
   preprint cited alongside the published version.

2. **The invitation also proposes a framing we did not adopt**: that "a
   metatranscriptomic manuscript on urban transmission would resolve this."
   This manuscript does not resolve urban transmission; it shows that the
   precondition for resolving it is not met in the public record. The letter
   above is written to the Topic's own stated scope rather than to the
   invitation's wording, because the invitation's framing would overclaim.

3. **Article type.** Original Research fits (there are data, models and
   results). Methods is defensible if the gate framework is the headline
   contribution rather than the deposits. Hypothesis and Theory is the weakest
   fit — the claims are empirical. Frontiers charges an APC on acceptance;
   confirm the fee and any institutional waiver before submitting.

4. **Author list and affiliation are final**: single author, Alexander G.
   Lucaci, Weill Cornell Medicine, New York, NY, USA, corresponding at
   agl4001@med.cornell.edu. The middle initial follows the author's own
   publication record (Gao et al. 2026 lists "Lucaci AG"); `CITATION.cff`
   gives the given name without it. Still absent, and needed by most
   journals at submission: an ORCID, a funding statement, and a
   department or division line if the journal requires one.

5. **Repository.** Renamed to `aglucaci/Sieve` on 2026-12-19 so the code and
   the project share a name; the old `aglucaci/EvoNexus` URL 301-redirects and
   git clones through it still resolve. The manuscript's data availability
   statement names https://github.com/aglucaci/Sieve directly.
