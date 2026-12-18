# Data sources

Every source is declared in [`config/datasets.yaml`](../config/datasets.yaml).
Nothing is downloaded implicitly: the acquisition step resolves each source to
a concrete file list, records a manifest with checksums, and only then
retrieves it.

## Why this pipeline no longer uses BtCN-Virome

The primary dataset was BtCN-Virome (Yan et al. 2025, Figshare
[10.6084/m9.figshare.24515056](https://doi.org/10.6084/m9.figshare.24515056)).
On 2026-12-17 the deposit was retrieved and inspected. It holds five files;
the only one carrying ecological metadata is an 8,014-byte zip containing
three text files:

| File | Rows | A row is |
| --- | --- | --- |
| `total.txt` | 98 | one pool × tissue |
| `intestine.txt` | 27 | one pool |
| `lung.txt` | 25 | one pool |

Their columns are a pool code, **one aggregate viral count** (`tvs` / `tv`),
climate and land-cover covariates, and a bat family. Every header in all three
files was searched for `virus`, `viral`, `lineage`, `votu`, `depth`, `read`,
`habitat`, `settle`, `urban` and `wild`. **All absent.**

That deposit supports a pool-level regression of viral richness on climate —
which is what the source paper did. It cannot support this pipeline, which
needs a library × lineage cell carrying a three-state response. There is no
detection matrix at any granularity, no per-library sequencing depth, and no
settlement-versus-wild label.

The source is kept in `datasets.yaml` as `enabled: false` rather than deleted,
so the finding is discoverable and a future deposit version can be re-checked
rather than re-argued.

## Primary dataset — Xin et al. 2025, small-mammal infectome

**Xin G, Wang D, Zhang X, … Deng Z, Shi M (2025).** *Infectome analysis of
small mammals in Southern China reveals pathogen ecology and emerging risks.*
Nature Communications 16:11299. DOI
[10.1038/s41467-025-66462-9](https://doi.org/10.1038/s41467-025-66462-9).

858 animals across 9 small-mammal species in 6 genera (*Bandicota*, *Berylmys*,
*Mus*, *Niviventer*, *Rattus*, *Suncus*), 9 regions of Guangdong, 2021–2022.
**2,408 sequencing libraries — one per tissue per animal, unpooled.**

| Data | Source | Retrieval |
| --- | --- | --- |
| Published analysis tables | GitHub `XinGY29/Infectome-Analysis-of-Small-Mammals-in-Southern-China`, `data/` | Contents API at a **pinned commit**, then per-file download |
| Sequencing run metadata | SRA [PRJNA1238520](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1238520) | Entrez RunInfo; FASTQ downloadable in `raw_reads` mode but unused |
| Reference sequences and trees | Figshare [10.6084/m9.figshare.28087307](https://doi.org/10.6084/m9.figshare.28087307) | Figshare API file manifest |
| Viral homologs | GenBank, queries in `config/genbank_queries.txt` | NCBI E-utilities, batched |

### What was verified, and what was not

**Verified by direct inspection, 2026-12-17:**

- `data/fig2_RPM_Table.csv` is **77 rows × 654 columns** — 76 pathogen
  lineages × 653 individual animals. Of its 49,628 cells, **48,464 (97.7%)
  are explicit zeros**. This is a real zero-inclusive detection matrix over a
  common panel, which is what the three-state response requires.
- SRA returns exactly **2,408 runs** for PRJNA1238520, matching the reported
  one-library-per-tissue-per-animal design.
- The Figshare deposit holds `phylogenetic trees.tar` (11.1 MB) and
  `Reference sequences.tar` (1.0 MB).

**Not verified — resolve before modelling:**

1. **The matrix is keyed by individual, not by library.** Mapping 653
   individuals onto 2,408 tissue libraries is harmonization work the inventory
   may not assume.
2. **It covers 653 of 858 reported animals.** The exclusion rule is unknown.
   An undocumented exclusion upstream of the model is exactly the kind of
   sampling structure this pipeline exists to account for, so it cannot be
   waved through.
3. **Per-library sequencing depth is not in the deposit.** It is recoverable
   from SRA RunInfo, and that join is required: the depth covariate is not
   optional.
4. **Habitat may be site-level only.** The paper tabulates agricultural versus
   residential settings by site. Whether a per-animal habitat field exists in
   the public tables is undetermined.

### The habitat contrast changes meaning

This is the most important consequence of the change of dataset, and it is a
scientific one rather than a technical one.

BtCN-Virome offered settlement versus wild. Xin et al. distinguishes
**residential from agricultural** land. Both are human-modified. A contrast
between them estimates a **human-modification gradient**, not a
settlement-versus-wild difference, and the two are not interchangeable in any
sentence of the manuscript.

The pipeline therefore does not binarize habitat by assumption:

- `config/metadata_mapping.yaml` carries **three** habitat categories —
  `settlement`, `agricultural`, `wild` — because collapsing agricultural land
  into either pole would silently change the estimand.
- `config/viral_filters.yaml` names the pair the primary contrast uses, under
  `habitat_contrast`. Libraries in any third category are excluded from the
  primary model and counted in the exclusion ledger, never folded into a pole.
- Whichever pair is configured must be the pair named in the manuscript's
  estimand.

## Pinning the GitHub source

A branch name is not a reproducible identifier. `datasets.yaml` pins
`ref` to a commit SHA, the acquisition step records the resolved commit in the
manifest, and it warns if `ref` is left as `HEAD`, `main` or `master`.
Subdirectories are listed but never descended into silently.

## Screening a candidate dataset

The decision that governs this project is not which dataset is largest but
which can supply a **three-state** response: detected, tested-and-absent,
never-tested. Most published virome supplements report positives only, and a
positives-only table is not a smaller version of what Sieve needs — the cells
it omits are exactly the ones carrying the information about absence.

That check is a script, not a judgement call:

```bash
sieve screen path/to/table.xlsx --out results/screen
sieve scan --out results/scan          # the whole registry
```

`sieve screen` reports, per file, whether it is a wide detection matrix, a
long detections table, a denominator table or annotation; what fraction of its
cells are explicit zeros; and which of depth, habitat and host species it
carries. It reads `.csv`, `.tsv`, `.txt`, Excel workbooks sheet by sheet, and
JATS `.xml` full text — the last because a review's evidence is often in the
article's own tables with no supplement to download at all. `sieve scan`
drives the same screener across every candidate in
[`config/screening_candidates.yaml`](../config/screening_candidates.yaml),
keeping each deposit in its own directory and recording a checksum.

**Two shapes satisfy constraint 2, not one.** The obvious one is a library ×
lineage grid whose zeros are explicit. The other is a *denominator table*: a
row saying "k of n tested were positive", where the negatives are `n - k` and
are therefore arithmetic rather than inferred. Prevalence and surveillance
tables take this form, and a matrix-only screener files them as annotation and
discards the one thing they are unambiguously good for. The catch is grain —
a row is a study or a stratum, not a library — so a `suitable` verdict on this
shape always carries a grain warning, and those rows belong in a prior or an
external check, never stacked into the same likelihood as library-level rows.

Three details are worth knowing, because each was a mistake an earlier version
made:

- **Many numeric columns is not a detection matrix.** BtCN-Virome's
  `intestine.txt` has 21 numeric columns of climate and land-cover values. A
  "mostly numeric columns" rule calls that a matrix, runs the zero-rate test
  on land-cover proportions and returns a confident, meaningless verdict. The
  screener instead asks what the column *names* are: a matrix is indexed by
  samples, whose identifiers share a naming skeleton (`M2112DBH01`,
  `M2112DBH02`, …), while covariates carry distinct semantic names (`hurs10`,
  `pet10`, `sfcwind10`, …).
- **A high zero rate is not enough on its own.** The Wuhan/Shenzhen OTU table
  is 93.4% explicit zeros and still unusable: its 56 rows are exactly the 56
  libraries that had at least one detection, so the row set is selected on the
  response. The screener catches this without needing the library list — in a
  sparse matrix, no row and no column being entirely zero is the signature. A
  real screened panel leaves some samples with nothing in them; Xin et al.'s
  has 89 of 653. (The file is unusable *as deposited*; the paper's own text
  repairs it — see below.)
- **A low zero rate is `undetermined`, not `suitable`.** A matrix filtered to
  lineages that appeared somewhere has zeros that look explicit but are
  conditioned on detection elsewhere. The screener refuses to guess, because a
  false `suitable` sends a study down a path that collapses months later while
  a false `undetermined` costs one manual look.

Every scan screens a known-suitable and a known-unsuitable control. If either
stops behaving as recorded, the screener has regressed and the rest of the run
is not to be trusted.

A `suitable` verdict is about **shape only**. Whether the zeros were produced
by screening every listed lineage in every listed sample at adequate depth is
a question for the source paper's methods, and then for the QC gates.

## Candidate datasets

### Xiang et al. 2026, Wuhan/Shenzhen — suitable after a documented repair

*Communications Biology* 9:1030, DOI 10.1038/s42003-026-10711-0. 1,072 rodents
pooled into 68 libraries across two megacities, with per-animal habitat on
eight levels (Urban_residential 511 … Field 24, Shrub 2), per-library depth and
per-library pool size. Two host species appear in both arms of the usable
contrast, so it clears gate G5, which Kane et al. 2024 fails.

`OTUtable.xlsx` — in the Figshare RAR only, not in the Springer supplement —
is 56 × 35 at 93.4% explicit zeros, and as deposited its rows are exactly the
56 libraries that had a detection. The paper closes the gap itself:

> "Among the 68 libraries analyzed, 56 libraries contained
> vertebrate-associated viruses."

and, separately, that no vertebrate-associated viruses were detected in any
*Rattus nitidus* library — a tested-and-absent claim in the authors' own words.
The Methods run the pipeline "for each library" and state that no rarefaction
or subsampling was performed to equalize depth; no exclusion rule is described
anywhere. The 12 libraries absent from the table are therefore true all-zero
rows, and the matrix reconstructs to 68 × 35. The 12 names and the citation
justifying the repair are recorded under `repair:` in
`config/screening_candidates.yaml`, so the reconstruction is reproducible and
attributable rather than re-derived by whoever next opens the file.

The zeros carry a floor rather than an unknown: cells are RPM, the smallest
non-zero value is 1.34, and the Methods set the presentation floor at RPM < 1.
A zero means "below one read per million non-rRNA reads" at a depth the deposit
publishes, which is exactly the kind of quantifiable floor the `unassessable`
state exists to distinguish from a missing cell.

The binding constraint is not the repair but the **pooling key**. Libraries
were pooled by species × geographic origin × year; habitat was never a pooling
key. 23 of the 68 libraries therefore mix habitat types, covering 413 of the
1,072 animals, and for those the exposure is undefined at the unit the
detections live on. A mixed library therefore takes habitat `unknown` and
leaves through the ordinary unknown-habitat path. It is never given a majority
habitat: that would attach a label to a library whose own animals partly
contradict it, manufacturing exposure certainty the design never had.

Mapping the eight published levels onto the canonical vocabulary gives
settlement 716 animals, industrial 182, greenspace 150 and agricultural 24,
leaving **45 of the 68 libraries habitat-pure** (settlement 30, industrial 8,
greenspace 7) over 659 animals. The usable primary pair is **settlement vs
greenspace: 37 libraries over 580 animals, 36 and 578 after gate G5**
(*R. norvegicus* 22/5, *R. tanezumi* 7/2; *R. nitidus* appears in settlement
only and drops out). So any primary analysis here is a 36 × 35 pooled design.

settlement vs industrial is reachable too, at 38 libraries, and is marginally
better powered — but an industrial estate is a second kind of built land, not
an ecological reference condition. Keep it as a sensitivity analysis.

An earlier version of this section said 46 libraries. That figure came from
lumping industrial estates, parks and fields into a single "non-residential"
arm. The four-way split gives 37, and 36 after G5.

(The apparent 1,073rd animal is a footnote row in Supplementary data 1. The
paper's 1,072 is correct.)

#### How to build it

```
sieve build-xiang <deposit_dir> --out results/harmonize_xiang2026
```

`<deposit_dir>` is a directory holding `supplementary_data_1.xlsx`,
`supplementary_data_2.xlsx` and `OTUtable.xlsx` (the last comes only from the
Figshare RAR, which needs `unar`; nested paths are searched, so the expanded
archive can be passed as-is). The command writes the canonical tables —
sites, hosts, libraries, viruses, detections — plus
`xiang2026_diagnostics.json`, and prints which habitat pairs the data can
actually support. It reads the 12 restored library IDs from
`config/screening_candidates.yaml` and refuses to run if the deposit has
changed such that those rows are already present. Nothing is bundled: a
missing file fails loudly rather than falling back to a stale copy.

The output drops straight into `sieve.quantify.matrix.build_analysis_frame`;
set `habitat_contrast` to settlement/greenspace for a run on this dataset, as
`config/viral_filters.yaml` documents. The implementation and its reasoning
are in `scripts/sieve/harmonize/xiang2026.py`.

### Which dataset should be primary

Measured 2026-12-17 from both deposits. The two candidates fail in opposite
places, and neither failure is fixable by analysis:

| | Xin et al. 2025 (Guangdong) | Xiang et al. 2026 (Wuhan/Shenzhen) |
|---|---|---|
| Unit of observation | **unpooled** tissue library | pooled, median 17 animals |
| Best matrix | Suppl. Table 4: 76 × 1,168 libraries, 98.35% zeros, 197 all-zero columns | OTUtable: 56 × 35, repairs to 68 × 35, 94.6% zeros |
| Assessable / total libraries | 1,168 of 2,408 | 68 of 68 |
| Per-library depth | four read counts per library | one (non-rRNA reads) |
| **Habitat label** | **not published at any level** | per animal, 8 levels |
| Usable for the primary contrast | **no** | yes, on 36 of 68 libraries |
| What the contrast would mean | farmhouse vs adjacent farmland | urban residential vs park / industry / field |

Xin has the right unit and no exposure variable. Xiang has the right exposure
and the wrong unit.

Xin's habitat is not merely absent from the deposit — it is **unrecoverable
from it**. The design placed 200 cages in each habitat at the *same*
localities: "2–3 cages at the corners of farmers' homes" versus "2–5 cages …
in brushwood or gullies of agricultural areas". Both arms share one
coordinate, 693 animals sit on 81 distinct coordinate pairs (up to 48 animals
on one), and the only published habitat information is Table 1's aggregate
agricultural/residential counts per region × season × species. No spatial join
can reconstruct a per-animal label, so this is a question for the authors, not
for a land-cover raster.

Two findings here stand on their own, whichever dataset is chosen:

- Xin's Supplementary Table 4 is keyed by **library**, which is the modelling
  unit, and is larger than the `fig2_RPM_Table.csv` currently configured
  (1,168 libraries vs 653 animals). Supplementary Table 2 publishes
  per-library depth directly, so SRA RunInfo is not needed for it.
- Its 1,240 absent libraries are `unassessable`, not negative. The exclusion
  rule is stated nowhere, is not a depth cut (retained and excluded libraries
  have overlapping depth distributions) and is not selection on the outcome
  (197 retained libraries are all-zero). This is exactly the case the
  three-state response exists for.

### The urban-rat literature, surveyed

Fifteen candidates are registered in
[`config/screening_candidates.yaml`](../config/screening_candidates.yaml) and
`sieve scan` re-runs the assessment of all of them. The survey behind that
registry, as of 2026-12-18:

| Candidate | Verdict | Why |
|---|---|---|
| Xiang 2026, Wuhan/Shenzhen | suitable after repair | the only urban dataset with a real non-residential arm and a detection matrix |
| Xin 2025, Guangdong | suitable, wrong question | unpooled and large, but publishes no habitat label |
| Urban rat review 2026 | suitable, aggregate | 70 studies, 145 rows, 40 with zero positives out of a stated denominator |
| He 2022, game animals | suitable, library grain | 239 libraries, no repair needed; a captivity axis, not an urbanisation one |
| Guangzhou rodents/shrews | unsuitable | all 13 tables screened; a row is a location × species group, not a library |
| Cambodia interfaces | suitable, aggregate | 750 rodents, 3 virus genera, urban/semi-urban/rural with stated denominators |
| Shandong surveillance | reachable | the registry's closest match to Sieve's habitat vocabulary, but one virus only |
| Madagascar THAIV | reachable | two host species with denominators; one lineage, within-settlement contrast |
| Helsinki brown rats | blocked | Cloudflare at the journal, 504 then 500 at Europe PMC; save the tables by hand |
| Suburban city rodents | unsuitable | seven supplementary sheets, every one annotation |
| Hainan Rattus | no artifact | reads at the National Microbiology Data Center, no processed table |
| Kane 2024, Yunnan | literature only | two habitats but no host species in both — fails G5 |
| Firth 2014, NYC | literature only | a genuine tested-and-absent PCR panel, but bacteria and one habitat |
| VIRION / CLOVER | literature only | positives-only by schema |
| BtCN-Virome | unsuitable | pool-level covariates, no detection cells; the scan's negative control |

The shape of the field is the finding. Urban rat studies are plentiful; urban
rat studies with a **comparison arm** are not, because a study designed to
describe city rats has no reason to trap outside the city. Of everything
surveyed, two datasets carry both arms and a usable matrix. One of them,
Xiang 2026, reaches the primary contrast with 37 of its 68 libraries; the
other, He 2022, is larger and cleaner but measures a different contrast.

### Two grains, which do not mix

Counting "studies" the way a reader would, the registry holds several that
satisfy constraint 2. Counting datasets that can enter the library-level
likelihood, it holds two. The gap between those numbers is the whole design
problem, and it is worth being explicit about which side any new source falls
on.

Two tiers, then, and they do not mix:

**Tier 1, library grain.** A row is a sequencing library; a cell is a
library × lineage detection; the habitat label belongs to the library.
Two datasets qualify, and they answer *different* questions:

| | Xiang 2026 | He 2022 |
|---|---|---|
| libraries | 68 (37 usable) | 239 |
| animals | 1,072 | 1,941 |
| matrix | 68 × 35 after repair | 239 × 102, no repair needed |
| zeros | 94.6% | 99.1% |
| axis | settlement vs greenspace | breeding farm / zoo / wild |
| floor | RPM < 1, inferred | RPM < 10, **stated on the sheet** |

He 2022 is the larger and the cleaner of the two. Its two tables agree on all
239 library names in both directions, so nothing has to be reconstructed, and
its abundance floor is declared in the sheet name rather than deduced from
the smallest surviving value. It is also not selection on the outcome, and
unusually the evidence sits on both margins: 125 of 239 library columns and
19 of 102 virus rows are entirely zero.

What it is not is more data for the same contrast. Its exposure variable is
captivity — breeding farm, zoo, wild — which maps onto `agricultural`,
arguably `settlement`, and `wild`. Fitting it gives an
agricultural-versus-wild estimand. Reporting that beside Xiang's
settlement-versus-greenspace estimand as though they were two measurements of
one quantity would be a straightforward error; they are two contrasts that
happen to share a model.

**Neither of them reaches the project's declared estimand, and one of them
nearly does.** `config/viral_filters.yaml` ships `exposed: settlement`,
`reference: wild`. Xiang has no wild arm at all, which is why that file
already records settlement/greenspace as the pair to set for a Xiang run.
He 2022 has a wild arm — 31 libraries of it — but no settlement arm *unless*
zoos are read as settlement. Doing so makes the declared contrast reachable
at 64 libraries, 47 after the overlap gate: the only such route in the whole
registry.

It is still the wrong call, and the builder defaults to `unknown` for that
reason. A zoo enclosure stands inside a city, but what it exposes an animal
to is keepers, imported feed and other captive species, not the city. An
estimate of urban exposure resting entirely on reading a zoo as a city is the
first thing a reviewer would pull at, and they would be right to. The option
exists (`--zoo-habitat settlement`) and is documented as possible rather than
advisable; if it is ever used, it belongs in a sensitivity analysis with the
assumption stated in the text, never in the headline number.

The measured agricultural-versus-wild ledger, which is what this deposit
actually supports: 24,378 cells harmonized → 23,422 eligible lineages →
20,188 known habitat → 10,094 entering the likelihood → **4,851 after the
overlap gate**, from 99 libraries, 49 lineage units and 105 positives. Seven
host species appear in both arms. (An earlier note here said eleven; that was
the count of species in at least two of breeding/zoo/wild, four of which pair
only through zoos.)

Nothing else in the surveyed literature is a plausible tier-1 candidate.

**Tier 2, aggregate grain.** A row is a stratum — a study, a country, a
habitat class — with positives over a stated denominator. Three sources
qualify: the One Health review (145 rows, 40 with zero positives), Cambodia
(3 genera × 3 interfaces × 2 seasons) and, pending Table 1, Shandong. These
have real negatives but no library, so they cannot be stacked beside tier-1
rows in one likelihood. Their honest use is a second observation model
sharing the lineage-level parameters, or an external prior — not more data
for the primary contrast.

The temptation to report "five studies" by concatenating the tiers should be
resisted. A habitat stratum pooling 300 rodents and a library pooling 17 are
not exchangeable units, and a model that treats them as one has a sample size
it cannot defend.

The systematic review is the one source whose negatives are beyond dispute,
and it is aggregate. That is not a coincidence: denominators survive
publication because prevalence is the point, whereas a virome paper's zeros
are a by-product nobody was asked to report.

### He et al. 2022 — built, on its own contrast

He et al. 2022 (*Cell* 185(7):1117-1129.e8, DOI 10.1016/j.cell.2022.02.014)
is built by `sieve build-he`. Table S2 is 102 viral species × 239 pooled
libraries of RPM at 99.10% zeros; Table S1 names all 239 with species, order,
province, city, sample type, collection date, pool size and living condition.
The two agree on every library name in both directions, so **no repair step
exists for this deposit** — unlike Wuhan/Shenzhen.

Its zeros are explicit, and both margins say so: 125 of 239 library columns
and 19 of 102 virus rows are entirely zero. A matrix assembled from
detections alone could show neither. The floor is declared rather than
deduced — the sheet is named `Table S2 virus_RPM (RPM>=10)` — so a zero means
"below 10 RPM in a screened library". Nothing is `unassessable`.

#### How to build it

```
sieve build-he <deposit_dir> --out results/harmonize_he2022
```

`<deposit_dir>` needs four files, and the builder refuses without all four:

```
curl -O https://ars.els-cdn.com/content/image/1-s2.0-S0092867422001945-mmc1.xlsx
curl -O https://ars.els-cdn.com/content/image/1-s2.0-S0092867422001945-mmc2.xlsx
curl -s 'https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/sra-db-be.cgi?rettype=runinfo&term=PRJNA793740' -o runinfo_PRJNA793740.csv
curl -s 'https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/sra-db-be.cgi?rettype=runinfo&term=PRJNA795267' -o runinfo_PRJNA795267.csv
```

**The RunInfo is not optional, and this is the one thing about the deposit
worth knowing before using it.** The published tables give RPM but never its
denominator, and `build_analysis_frame` filters on
`effective_depth.notna() & > 0`. Without depth every row is dropped, and the
build would otherwise appear to succeed while contributing nothing. Depth
therefore comes from SRA RunInfo for PRJNA793740 and PRJNA795267, whose
`LibraryName` column matches Table S1's `Library` exactly — 239 runs, one per
library, in both directions. Those are post-QC spots, which *approximates*
rather than reproduces the authors' normalisation; the builder records that
in `effective_depth_definition` rather than implying the two are the same.

#### The axis is captivity, not urbanisation

`Living condition` is Breeding 175, Zoo 33, Wild 31. Breeding farms are
animal agriculture, so they map to `agricultural`; wild maps to `wild`. Zoos
are left **`unknown` by default**. A zoo enclosure stands inside a settlement,
but the animal's exposure is to keepers, imported feed and other captive
species rather than to a city, and calling it `settlement` would quietly make
zoo pangolins comparable to city rats. `--zoo-habitat settlement` decides
otherwise; the diagnostics record which way it went either way.

That choice is load-bearing, so it is worth stating what it costs. With zoos
left `unknown`, the declared settlement-vs-wild contrast is unreachable here.
With `--zoo-habitat settlement` it becomes reachable at 64 libraries, 47
after the overlap gate, over 5 shared species — the only route in the whole
registry to the *declared* estimand. That is not a reason to take it. The
contrast would rest entirely on reading a zoo as a city, and a result that
depends on one debatable recode is not a result.

#### What it yields

On its own axis, agricultural versus wild:

| stage | cells |
|---|---|
| harmonized | 24,378 |
| assessable | 24,378 |
| eligible lineages | 23,422 |
| known habitat | 20,188 |
| **entering the likelihood** | **10,094** |
| after the overlap gate (G5) | 4,851 |

That final figure is **99 libraries, 49 lineage units, 105 positives**, over
seven host species present in both arms: *Callosciurus erythraeus*,
*Erinaceus amurensis*, *Hystrix brachyura*, *Marmota himalayana*, *Myocastor
coypus*, *Sciurus vulgaris* and *Vulpes lagopus*. For comparison, Xiang 2026
reaches the declared-style contrast with 703 cells from 37 libraries and 19
lineage units. He is roughly seven times the size — on a different question.

One caution about reading `build_analysis_frame` output for this deposit.
Run under the declared settlement-vs-wild contrast with zoos left `unknown`,
it returns `status: "ok"` with 496 cells from 31 libraries that are **all
`wild`** — a one-armed frame, which G5 then empties. The status is not a
claim that a contrast exists; check that both poles are populated before
trusting a run.

## Harmonizing what is available

One command builds canonical tables from every suitable deposit it can find:

```bash
sieve harmonize-available ~/Downloads --out results/harmonize_all --combine
```

It searches the directories given (subdirectories included), runs each
dataset's builder, and writes `harmonized.md`. Individual builders can be run
on their own:

```bash
sieve build-xiang path/to/wuhan_shenzhen --out results/harmonize_xiang2026
```

```bash
sieve build-xin path/to/xin_supplementary --out results/harmonize_xin2025
```

```bash
sieve build-he path/to/he2022_deposit --out results/harmonize_he2022
```

`harmonize-available` finds the He deposit only when the RunInfo CSVs are
beside the spreadsheets. The probe deliberately requires all four files: one
that accepted the spreadsheets alone would let discovery claim the deposit
and then fail inside the build, which reads as a broken builder rather than
an incomplete download.

A word on what `reaches_contrast` means in that report. It is **no** for He
et al. 2022, and that does not mean the deposit has no habitat variable — it
has two real arms. It means those arms are not the pair declared in
`config/viral_filters.yaml`. The flag answers "can this deposit address the
project's stated estimand?", never "does this deposit have habitat data?".

Each builder is dataset-specific on purpose. The generic column mapping in
`harmonize/canonical.py` cannot express "these 12 rows were omitted and the
paper says why", or "habitat exists per animal but the detections are pooled
across it", and a mapping that silently approximated either would produce a
table that looks correct.

What the two currently produce:

| | Xiang 2026 | Xin 2025 |
|---|---|---|
| libraries × lineages | 68 × 35 | 2,408 × 77 |
| cells | 2,380 | 185,416 |
| assessable | 2,380 | 89,936 |
| unassessable | 0 | 95,480 |
| positive | 129 | 1,485 |
| reaches the habitat contrast | yes | **no** |

Xin's 1,240 unassessable libraries are the three-state response doing its job:
the published matrix covers 1,168 of 2,408 and the paper states no exclusion
rule, so those cells carry no response and are never imputed as zeros.

**`--combine` concatenates, it does not merge.** Canonical IDs are namespaced
by dataset so the union is mechanically safe, but a pooled library and an
unpooled one are not the same unit, and the report says which part of the
union is inert for the primary estimand. Run end to end, the combined ledger
is the honest summary of this whole project:

```
start                   187796
assessable_only          92316     <- Xin's unscreened libraries leave
eligible_lineages        50268     <- eukaryotes, bacteria, ineligible families
known_habitat             1295     <- everything without a habitat label leaves
pool_rare_lineages        1295
final                      703
```

187,796 harmonized cells, 703 of which can speak to settlement versus
greenspace, from 37 libraries and 19 lineage units. Every step between the two
numbers is a named line rather than a silent filter.

## Environmental covariates

Opt-in and disabled by default. ERA5-Land and land-cover products are joined
only when the source metadata carries geographic and temporal resolution that
supports them; place pre-extracted per-site covariates under
`data/external/`. Covariates are included in model M4 only if at least 80% of
modelled cells have a value.

## Acquisition modes

- `processed_only` (default) — processed tables, metadata, alignments, trees,
  plus SRA RunInfo (small, and it is what links runs to libraries).
- `raw_reads` — additionally retrieves FASTQ with per-run checksums and
  resumable caching. **No analysis stage consumes these files.**
  Reconstructing library-level detections against a consistent reference
  catalog would need a mapping and thresholding stage that Sieve does not
  implement; detections and assessability come from the published deposit's
  own screening metadata. The pipeline refuses this mode unless
  `--allow_unused_read_download true` is passed, so that a run cannot silently
  cost terabytes of transfer without changing a single result.

## Licensing

The pipeline code is MIT. **The datasets are not.** The Xin et al. GitHub
repository carries no explicit licence file and the Figshare deposit declares
none; check both, and the terms attached to each NCBI record, before
redistributing any derived data. Cite the source publications independently of
citing Sieve.

## What the manifest records

For every source: repository identifier, filenames, URLs, retrieval date in
UTC, SHA-256 checksums, deposit version or commit SHA and license, and — for
sources that could not be reached — the failure, so a partial run is visible
rather than silent.

## Writing the study list out for people to read

The registry is YAML, which is right for a pipeline and wrong for a
collaborator. `sieve bibliography` turns it into a Word document, one section
per study:

```bash
sieve bibliography --registry config/screening_candidates.yaml \
  --exclude-status literature_only \
  --out results/urban_rat_studies.docx \
  --title 'Urban rodent virome studies: a screened study list'
```

It also takes bare identifiers, so it works for any reading list, not just
this project's:

```bash
sieve bibliography --doi 10.1038/s42003-026-10711-0 10.1016/j.cell.2022.02.014 --out reading.docx
```

Each section carries a formatted reference, the screening verdict and habitat
axis from the registry, a sample size, up to three method sentences, and the
curated note recording what screening found.

Two things about it are deliberate and matter more than the formatting.

**It will not invent a field.** The reference comes from Crossref and the
abstract from Europe PMC, both at generation time. Where retrieval failed,
the document prints what is missing — `[no journal retrieved]`, or a "Gaps in
this entry" heading — instead of leaving a gap a reader would fill in
charitably.

**It separates numbers we counted from numbers it guessed.** A `sample_size`
written into the registry by hand is reported plainly, because someone
counted it from the deposit. A sample size pulled out of an abstract by
regular expression is printed in orange and suffixed `CHECK`, because reading
prose for numbers is unreliable: it is right often enough to be useful and
wrong often enough that an unmarked value would eventually end up in a paper.
The same applies to the method sentences, which are headed "Methods, as the
abstract states them" — they are quotations, not our summary of the study.
`--offline` skips the network entirely and uses only the registry's own
fields.

The script is [`scripts/sieve/acquire/bibliography.py`](../scripts/sieve/acquire/bibliography.py);
Word output needs `python-docx`, and every other Sieve command runs without it.

## The deeper screen: assessing a candidate, not just a file

`sieve screen` asks one question about one file — does this table carry a
three-state response? That is necessary and nowhere near sufficient. The
Guangdong deposit passes it with 185,416 clean cells and contributes nothing,
because it has no habitat label. `sieve assess` asks the rest of the
questions:

```bash
sieve assess --out results/suitability_scan.md
sieve assess --print-report          # the full written report
```

Seven criteria, applied to every candidate:

| Criterion | Asks |
|---|---|
| retrieved | has the artifact actually been obtained and screened? |
| three-state response | is tested-and-absent distinguishable from never-tested? |
| library grain | is a row one library, or something coarser? |
| two habitat arms | are there two categories to contrast? |
| host overlap (G5) | does any host species appear in both arms? |
| depth denominator | is per-library depth published or recoverable? |
| lineage breadth | are there enough lineages for a lineage-level model? |

**It reads structured fields, never the prose note.** Each candidate carries
an `assessment:` block — unit, response shape, habitat arms, overlap count,
depth source, lineage count, country — with a line recording how each was
established. A note is written for a human reader and reads as confident
whether or not the underlying fact was checked; a field is either filled or
it is not.

**An unknown is never a pass.** A criterion that cannot be decided returns
`unknown`, names the field that would settle it, and blocks promotion to
tier 1. This is the same discipline as the three-state response itself, moved
up a level: an unmeasured thing is recorded as unmeasured rather than
defaulted to the convenient value. The report ends with a list of exactly
which fields are missing from which candidate, so filling them can only move
a candidate up or confirm it down.

### What the scan currently says

Of 17 candidates: **2 tier 1**, **1 tier 1 pending a label**, **5 tier 2**,
**1 blocked**, **8 unusable**.

The one borderline call worth knowing about is `tier1_pending_label`. Xin
2025 is right in every respect except that no published file carries a
habitat label — but the authors analysed habitat as a variable and report
aggregate counts in Table 1, so the label demonstrably exists upstream.
Calling that "unusable" alongside a positives-only table would be wrong: one
is an email away, the other cannot be fixed at all. The tier applies **only**
where the registry records that evidence explicitly. Without it, an absent
label is just an absent label.

### Geography

9 of 17 candidates are Chinese, 8 are not — Cambodia, Finland, Madagascar,
the United States, Australia, Germany and two multi-country compilations.
The concentration is a property of the field rather than of the search.
Large metatranscriptomic rodent surveys that deposit a library-by-lineage
matrix have overwhelmingly come from Chinese groups; the non-Chinese
literature is mostly targeted assays reported as prevalence, which is why
every non-Chinese candidate lands in tier 2 or below.

**Both tier-1 datasets are Chinese, and that is a limitation of the analysis,
not just of the search.** It belongs in the discussion rather than in a
footnote: the primary estimate rests on rodents from two Chinese sampling
programmes, and any claim about urbanisation and viral detection in general
is an extrapolation beyond that.

The most instructive non-Chinese entry is Campbell et al. 2020, red fox
viromes across an Australian urban-rural gradient. Its design is exactly what
this project wants — one host species in both arms, so the overlap gate
passes on a single species, and a library table with land use and pool size.
It fails anyway, because the virus table is one row per virus discovered. For
a given lineage there is no way to tell a library that was negative from one
that was never compared against it, and no amount of further sampling in that
format would fix it. Host being a carnivore rather than a rodent is not the
problem; the estimand is a habitat contrast over host species seen in both
arms, and nothing in the model requires *Rattus*.

The script is
[`scripts/sieve/acquire/suitability.py`](../scripts/sieve/acquire/suitability.py).

## A contrast needs both of its poles

`build_analysis_frame` returns `status: "single_arm"` when the frame it built
has libraries at only one pole of the configured contrast, and names the
empty pole in the ledger:

```
final        496  Cells entering the likelihood
single_arm   496  NOT ESTIMABLE: no libraries at exposed (settlement)
```

The failure this prevents is quiet rather than loud. A one-armed frame is not
empty and not malformed; it passes every filter, and a model fitted to it
converges. `U` is simply constant, so the habitat coefficient is identified
by nothing and its posterior is its prior. Before the guard, such a frame was
returned as `ok`.

It is worth being blunt about how close this came to mattering. Under the
**shipped default** pair in `config/viral_filters.yaml` — `exposed:
settlement`, `reference: wild` — *both* tier-1 datasets are one-armed:

| | cells | exposed libraries | reference libraries | old status | new status |
|---|---|---|---|---|---|
| Xiang 2026 | 540 | 30 (settlement) | 0 (wild) | ok | single_arm |
| He 2022 | 496 | 0 (settlement) | 31 (wild) | ok | single_arm |

Neither number is the one this project reports. Xiang's 703 cells require the
pair to be retargeted to settlement/greenspace, and He's 10,094 to
agricultural/wild. `viral_filters.yaml` has said so in prose since the Xiang
build — the comment knew, and the code did not. A guard in a comment is a
note to whoever reads it.

`single_arm` is not an error. The frame is real, it is worth writing out, and
the dataset may well carry a reachable contrast under a different pair — that
is exactly what `habitat_contrast` is for. What it must not be called is
`ok`, because `ok` is what the CLI's exit code and the report both read as
"this estimate stands".

One behaviour is worth knowing because it is easy to meet by accident. With
`require_known_habitat=False`, `U` is coded as `habitat == exposed`, so every
level that is not the exposed one falls into the reference pole — including
levels that are not the declared reference. The guard is satisfied and the
status is `ok`, which is right for what was asked, but the reference pole is
then "not settlement" rather than "wild". That is a modelling decision and it
belongs to the caller; the test suite pins it so it cannot drift silently.

## Fetching the deposits, and pinning them

Until now the registry's `artifacts:` URLs were only ever followed by hand,
into a scratch directory. That is a reproducibility hole with a particular
shape: the real-deposit tests resolve their paths through environment
variables and **skip silently** when the directory is gone. A cleared
scratchpad did not fail the suite — it quietly stopped checking. The suite
stayed green while three of the most important tests in it stopped running.

`sieve fetch` closes that:

```
sieve fetch                      # everything the registry lists, into data/external/
sieve fetch --only he2022_game_animals
sieve fetch --check              # verify what is on disk, no network
sieve fetch --force              # re-download a file that drifted
sieve fetch --repin              # accept a deposit the publisher changed
```

Each candidate gets a directory named after its registry id, and the
builders read straight from it:

```
sieve build-he    data/external/he2022_game_animals
sieve build-xiang data/external/wuhan_shenzhen_megacities
```

`data/external/**` is already gitignored, so the deposits are never
committed. The checksums are.

### A pin is a promise, and a mismatch is a refusal

The first fetch records every artifact's SHA-256 in
`config/deposits.lock.json`. After that, **a download that does not match its
pin is never written to disk**. The publisher may have corrected the file or
the CDN may have served something else; either way the honest outcome is to
stop and say so, not to overwrite the file the analysis was validated
against. Re-pinning is a deliberate act (`--repin`), never a side effect of
fetching.

The lockfile is kept separate from the registry on purpose. The registry is
hand-curated YAML, full of folded scalars, comments and a deliberate key
order, written for people. Round-tripping it through a YAML dumper to add two
machine-generated fields would silently reformat all of it.

The exit codes distinguish three states, because *present* and *verified* are
not the same claim:

| exit | meaning |
|---|---|
| 0 | every artifact matched its pin |
| 2 | everything arrived, but something had no pin to check it against |
| 1 | something failed, drifted, or is missing |

### Archives are opened by name, never by discovery

Xiang's `OTUtable.xlsx` exists only inside a 12 MB RAR; the Springer
supplement does not carry it, and the builder cannot run without it. So an
artifact may declare the members to lift out:

```yaml
extract:
  - member: "Data_Commsbio260708/Additional processed data/OTUtable.xlsx"
    as: OTUtable.xlsx
```

Members are declared, never discovered, so an archive cannot add files nobody
asked for. `bsdtar` writes the member to stdout rather than to a path, so no
path inside the archive is ever used as a path on disk, and the `as` name
must be a plain filename. Extracted members are pinned like anything else.

### What building it found

Writing the fetcher turned up three defects in the registry that reading it
had not:

- **`btcn_virome`'s URL pointed at figshare's article listing, not the file.**
  3,739 bytes of JSON had been saved under a `.zip` name. The weak size check
  — compare what arrives against the `approx_bytes` someone recorded — caught
  it on the first run.
- **`xin2025_guangdong` listed one of the three files its builder reads.** The
  two Springer tables were missing, so a deposit assembled from the registry
  alone could never have been built. The registry had never been a complete
  description of that dataset.
- **He's SRA RunInfo was not described at all.** It is the only source of the
  depth denominator, and `build_he2022` refuses without it, but nothing in the
  registry said where it came from. It is now two ordinary artifacts.

None of these were visible while the deposits were assembled by hand, because
a hand that has already found a file does not notice that the registry cannot
find it.
