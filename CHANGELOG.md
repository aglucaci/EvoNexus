# Changelog

All notable changes to Sieve are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### One command, and the restriction that never ran

`sieve analyze --dataset <id>` runs build, QC, matrix and the fit under one
output root, resolving the contrast once instead of repeating `--dataset`
three times across four invocations. A failed critical gate skips the fit and
exits 2; `--despite-gates` fits anyway, labelled, with the gate unchanged.

Running it surfaced two silent no-ops, both of which had been reporting
results that were not what their labels claimed:

- `_restrict_overlap_only` required the literal columns `settlement` and
  `wild` and returned an **empty frame** for any other pair. An empty frame is
  reported as `not_estimable`, so the one sensitivity analysis that asks
  whether the contrast rests on a within-species comparison answered "cannot
  tell" for both real deposits — each of which does have host species at both
  poles. It now reads the poles off the frame. Xiang's overlap-only estimate
  is 0.0575 [-0.0021, 0.1163] over 684 cells, against 0.0600 unrestricted:
  the restriction moves it little, and widens it across zero.
- `_restrict_no_pools` silently returned the **unrestricted** frame whenever
  the host table was absent, which it always was when `sieve bayesian` was
  invoked without `--processed-dir`. It therefore reported a passing
  pooling-free sensitivity over all 703 Xiang cells that had never been
  restricted. `analyze` passes the tables, and the honest answer for Xiang is
  `not_estimable`: all 68 of its libraries are pools.

`contrast_levels` moved from `sieve.bayesian.contrast` to
`sieve.quantify.matrix`, beside the code that assigns `U`, so the restrictions
can use it without the Bayesian layer.

One more mislabelled pole: the sampler's console note was formatted as
`standardized difference (settlement - wild)` regardless of the pair fitted.
It now prints the row's own label. That is the sixth such site; the pattern
throughout was correct arithmetic under a hard-coded name.

## [Unreleased]

### Added
- **Per-dataset habitat contrasts, and the first real-data runs.** The
  shipped estimand is settlement versus wild and neither built deposit can
  reach it: He 2022 has no settlement arm, Xiang 2026 has no wild arm. Each
  dataset's pair is now declared under `dataset_contrasts` in
  `config/viral_filters.yaml` and selected with `--dataset` on `sieve qc` and
  `sieve matrix`. An undeclared id is an error, never a fall back to the
  default — falling back is how a one-armed frame happens. The declared
  `rationale` is copied into the run record and the QC report, so a result
  travels with the reason its estimand was chosen.
- **`--cores` on `sieve bayesian`.** The sampler already honoured a `cores`
  setting from `priors.yaml`; nothing could reach it from the command line.
  PyMC's multiprocessing pool dies with an `EOFError` on the larger frame
  here, and a dead worker surfaces as a missing output file rather than a
  clear failure.
- **`docs/WORKFLOW.md` gains "Running a real dataset"** — the full command
  sequence, and what the gates say about each deposit.

### Fixed
- **G4 and G5 were hard-coded to settlement/wild**, so no real deposit could
  pass them regardless of what it carried. Every gate now receives the
  `(exposed, reference)` pair under test. This was the reason `sieve qc` on
  real data reported "0 libraries in habitat 'settlement'" for a dataset that
  never claimed to have one.
- **The posterior contrast table labelled its rows "settlement" and "wild"
  whatever was compared.** A settlement-versus-greenspace run produced a
  table that said "wild" — the estimand misnamed on the one table a reader
  looks at. The poles are now read off the frame. The same assumption was in
  `reference_population`, where it silently skipped the host-overlap
  restriction for any dataset not using the default pair.
- **The critical-failure message named settlement-versus-wild** regardless of
  what the run tested.

### Notes
- **Both datasets are stopped by QC, and no threshold was moved.** He 2022
  passes G4 (175 agricultural / 31 wild libraries) and fails G5 at 29.1% of
  libraries in overlap-supported species against a 30% floor. Xiang 2026
  fails G4 with 7 greenspace libraries against a floor of 15, and 66.2% of
  libraries habitat-classified against a 70% floor. `primary_model_allowed`
  is false for both; the pipeline routes to the descriptive branch. Failing
  by nine tenths of a percentage point is exactly the case where moving a
  threshold is most tempting and least defensible.

### Changed
- **The word "provenance" is gone from the repository** — 38 uses across 27
  files, in four different roles, each replaced with the plainer term for
  what it actually meant:
  - `sieve/core/provenance.py` -> `sieve/core/run_record.py`. The module's
    own first line already said "Run records"; only its filename disagreed.
  - The crosswalk's `provenance` column -> **`produced_by`**, which is what it
    holds: the module that wrote the mapping. It sits beside `source_table`
    and `source_column`, where a second "source"-ish word would have been
    worse than the one removed.
  - `_provenance_report` -> `_run_report`, and the report's `## Provenance`
    heading -> `## Run record`.
  - Prose: "provenance-aware pipeline" -> "auditable pipeline"; "data
    provenance" -> "data sources"; figure S1's title now reads "Data
    availability, sources and exclusions".
  `docs/DATA_DICTIONARY.md` was regenerated from the schema rather than
  hand-edited.

  **This renames a column in the canonical `crosswalk` table.** Anything
  already built under the old name must be rebuilt; `data/processed/**` is
  gitignored and regenerable, so nothing committed carries it.

### Fixed
- **The CI lint job was failing, and had been.** `ruff check scripts tests`
  reported four RUF043 errors: `pytest.raises(match=...)` patterns containing
  unescaped `.`, which silently matched any character. Now raw strings with
  the dots escaped, so the patterns assert what they appear to assert.
- **`environment.yml` pinned ruff to `>=0.3`**, so a fresh environment got
  whatever was newest and disagreed with CI about what was clean — the exact
  hazard `ruff.toml` documents. Pinned to `==0.17.4`, matching
  `requirements-ci.txt`.

### Added
- **`pyproject.toml`, and a real `sieve` command.** The package had no build
  metadata, so there was no way to install it: every documented invocation
  was `PYTHONPATH=scripts python -m sieve.cli`. `pip install -e .` now puts
  `sieve` on `PATH`, with extras `bayes` (PyMC/ArviZ/PyTensor), `docs`
  (python-docx), `dev` and `all`. README, CONTRIBUTING, `docs/WORKFLOW.md`
  and `docs/REPRODUCIBILITY.md` use the installed command throughout.
- **`tests/test_packaging.py`** — reads the imports out of the source and
  fails when one is declared nowhere, when a hard dependency is imported
  nowhere, when an optional dependency is imported at module scope, or when
  `environment.yml` does not cover `pyproject.toml`. This is the guard that
  would have caught the openpyxl omission below.

### Fixed
- **`openpyxl` was required and declared nowhere.** Every deposit builder
  reads .xlsx through pandas, and pandas ships Excel support only as an
  extra, so it never arrives on its own. It went unnoticed because Anaconda's
  base environment includes it — the defect was invisible exactly where the
  code is developed and fatal exactly where it is first installed. Now
  declared in `pyproject.toml`, `environment.yml`, `requirements.txt` and
  `requirements-ci.txt`.
- **`pytensor` was imported but undeclared**; now part of the `bayes` extra.
- **`environment.yml` declared four packages nothing imports** — networkx,
  biopython, xarray and netcdf4 — in the package, in `bin/`, or in any
  Nextflow module. Removed; add one back when something imports it.
- **`environment.yml` now installs libarchive**, which provides the `bsdtar`
  that `sieve fetch` uses to open publisher archives.
- **The README's clone URL pointed at `aglucaci/Sieve`**, which does not
  exist. The repository is still `aglucaci/EvoNexus`.

### Added
- **`sieve fetch` — retrieve the registered deposits and pin them.** The
  registry recorded every artifact's URL, but those URLs were only ever
  followed by hand into a scratch directory. The real-deposit tests resolve
  their paths through environment variables and skip silently when the
  directory is gone, so a cleared scratchpad did not fail the suite — it
  quietly stopped checking. `sieve fetch` downloads each artifact into
  `data/external/<candidate_id>/`, where the builders read it directly, and
  records its SHA-256 in `config/deposits.lock.json`. `--check` verifies on
  disk without touching the network, `--force` re-downloads, `--repin`
  accepts a deposit the publisher changed. Exit 0 means every artifact
  matched its pin, 2 that something arrived with no pin to check it against,
  1 that something failed or drifted — *present* and *verified* are not the
  same claim.
- **A download that fails its pin is never written.** Not written and then
  flagged: not written. Re-pinning is deliberate, or the pin means nothing.
- **Declarative archive extraction.** An artifact may name members to lift
  out (`extract: [{member: ..., as: ...}]`). Xiang's `OTUtable.xlsx` exists
  only inside a 12 MB RAR that the Springer supplement does not carry, and
  the builder cannot run without it. Members are declared, never discovered;
  `bsdtar` writes them to stdout, so no path inside an archive is ever used
  as a path on disk.

### Fixed
- **`btcn_virome`'s artifact URL pointed at figshare's article listing, not
  the file.** 3,739 bytes of JSON had been stored under a `.zip` name. The
  weak size check — what arrived against the `approx_bytes` on record —
  caught it on the first run. Now the file's own download URL.
- **`xin2025_guangdong` listed one of the three files its builder reads.**
  The two Springer tables were absent, so a deposit assembled from the
  registry alone could never have been built. The registry had never been a
  complete description of that dataset; nobody noticed, because the files had
  always been fetched by hand.
- **He 2022's SRA RunInfo is now described in the registry.** It is the only
  source of the depth denominator and `build_he2022` refuses without it, but
  nothing recorded where it came from.
- **The real-deposit tests no longer default to a scratch path.** They
  resolve to `data/external/<candidate_id>` under the repository root, so
  `sieve fetch` makes them run rather than skip. The environment variables
  still override.
- **`xin2025_guangdong`'s `approx_bytes` was a round 500000 estimate**; the
  file is 120,898 bytes.

### Fixed
- **`build_analysis_frame` no longer reports a one-armed contrast as `ok`.**
  A frame could survive every filter, be large, and carry libraries from one
  pole only: `U` is then constant, the habitat coefficient is identified by
  nothing, and the posterior returns the prior. Nothing downstream noticed,
  because nothing downstream looked. The frame now gets `status: "single_arm"`,
  a `single_arm` row in the ledger naming the empty pole, and
  `n_libraries_exposed` / `n_libraries_reference` / `empty_poles` in the
  summary. The check is on the coded `U`, not on habitat names, so it holds
  when `require_known_habitat` is False and the reference pole is a mixture.
  `single_arm` is deliberately not an error — the frame is real and the
  dataset may carry a reachable contrast under a different pair — but it is
  not `ok`, which is what the CLI and the report read as "this estimate
  stands".
- This was not hypothetical, and it was worse than reported. Under the
  **shipped default** contrast (`settlement` vs `wild`), *both* tier-1
  datasets produce a one-armed frame and both previously returned `ok`:
  Xiang gives 540 cells from 30 settlement libraries and no wild arm; He
  gives 496 cells from 31 wild libraries and no settlement arm. The correct
  figures appear only once the pair is retargeted — Xiang 703 cells
  (settlement vs greenspace), He 10,094 (agricultural vs wild).
  `config/viral_filters.yaml` has warned about this in prose since the
  Xiang build; the comment knew and the code did not.

### Added
- **`sieve assess`** — scores every registered candidate against seven
  explicit criteria (retrieved, three-state response, library grain, two
  habitat arms, host overlap, depth denominator, lineage breadth) and places
  it in a tier. It reads structured `assessment:` fields only, never the
  prose note: a criterion that cannot be decided returns `unknown`, names the
  field that would settle it, and is **never read as a pass**. Nothing
  reaches tier 1 without an explicit yes on every blocking criterion.
  Current placement of 17 candidates: 2 tier 1, 1 tier 1 pending a label,
  5 tier 2, 1 blocked, 8 unusable.
- A `tier1_pending_label` tier for a source that is right in every respect
  except that its habitat label is unpublished — and only where the registry
  records, with evidence, that the label exists upstream. Xin 2025 is the
  only member. Without that declared evidence an absent label is simply an
  absent label, and the candidate is unusable.
- An `assessment:` block on all 17 candidates giving country, region, unit,
  response shape, habitat arms, host overlap, depth source and lineage count,
  each with a line saying how it was established.
- Two non-Chinese candidates from a survey that looked for a designed
  urban-versus-non-urban comparison rather than for rats:
  **Campbell et al. 2020** (*Virus Evol* 6(2):veaa065), red fox viromes
  across an Australian urban-rural gradient, and **Sachsenroder et al. 2014**
  (*J Gen Virol* 95:2734-2747), Berlin urban rats. Both
  positives-only, both recorded as such.
  The red fox study is the registry's most instructive near-miss: the design
  is exactly right, one host species sits in both arms so G5 would pass on a
  single species, and Table 1 even gives ten libraries with land use and pool
  size. Table 2 is still one row per virus discovered, so for any given
  lineage a negative library is indistinguishable from an uncompared one.
- The Word study list now groups by suitability tier, states where each study
  is from, and prints the per-criterion verdicts. It calls `sieve assess`
  rather than restating its conclusions, so the document cannot drift out of
  step with the registry.

### Fixed
- The overlap criterion treated an *unrecorded* habitat as proof that there
  were no arms to overlap, so a candidate with no `assessment:` block at all
  came out `unusable` rather than `undetermined` — ignorance reported as a
  finding, which is the one inference this module exists to refuse. Caught by
  a test, not by inspection.

### Added
- **`sieve build-he`** — canonical tables from the He et al. 2022 deposit,
  and the dataset is registered in `harmonize/available.py` so
  `sieve harmonize-available` discovers it. Verified against the real
  deposit: 239 libraries x 102 lineages = 24,378 cells, 219 positive, 99.10%
  zero; 1,941 animals over 18 species with 26 libraries carrying no pool
  size; all seven tables validate clean with no foreign-key problems.
- The builder **requires SRA RunInfo** for PRJNA793740 and PRJNA795267 and
  refuses without it. The deposit publishes RPM but not its denominator, and
  `build_analysis_frame` filters on `effective_depth.notna() & > 0`, so a
  depth-less build would write valid-looking tables that contribute zero
  rows. `LibraryName` matches Table S1's `Library` exactly — 239 runs, one
  per library, both directions. The depths are post-QC spots, which
  approximates rather than reproduces the authors' normalisation; the
  builder says so in `effective_depth_definition` instead of implying they
  are the same quantity.
- `--zoo-habitat`, default `unknown`. Breeding maps to `agricultural` and
  Wild to `wild`, but a zoo enclosure is a built structure whose animals are
  exposed to keepers and imported feed rather than to a city, so the 33 zoo
  libraries stay out of every contrast unless the caller decides otherwise.
  Recorded either way in the diagnostics.
- The agricultural-vs-wild ledger: 24,378 harmonized -> 23,422 eligible
  lineages -> 20,188 known habitat -> **10,094 entering the likelihood**, and
  **4,851 after the overlap gate**, from 99 libraries, 49 lineage units and
  105 positives over seven host species present in both arms.

### Changed
- `reaches_contrast` in `harmonize/available.py` is documented as meaning the
  **declared** contrast only. It is `False` for He et al. 2022, which has two
  real habitat arms; they are simply not the declared pair.
- The `He et al. 2022 — not enabled` section of `docs/DATA_SOURCES.md` said
  its table had not been inspected. It has been; the section now records what
  the deposit holds and how to build it.

### Known limitation
- Run under the declared settlement-vs-wild contrast with zoos left
  `unknown`, `build_analysis_frame` returns `status: "ok"` for this deposit
  with 496 cells from 31 libraries that are **all `wild`** — a one-armed
  frame that the overlap gate then empties. `status: "ok"` is not a claim
  that a contrast exists; nothing currently checks that both poles are
  populated.
- With `--zoo-habitat settlement` the declared settlement-vs-wild contrast
  does become reachable here (64 libraries, 47 after the overlap gate, 5
  shared species) — the only route to the declared estimand anywhere in the
  registry. It is not recommended: the contrast would rest entirely on
  reading a zoo as a city.
- **He et al. 2022 (*Cell* 185:1117-1129.e8) is no longer blocked, and is
  `verified_suitable` at library grain** — the second library-grain dataset in
  the registry and the larger one. PMC still serves a reCAPTCHA on its
  download endpoint, but *Cell* is Elsevier, and the Elsevier CDN serves both
  supplementary spreadsheets once the PII is known; the PII came from
  Crossref. The same route that retrieved `guangzhou_rodent_shrew`; nothing
  was worked around. Table S2 is 102 viral species x 239 libraries of RPM at
  99.10% zeros, Table S1 names all 239 libraries with pool size and
  `Living condition`, and the two agree in both directions, so no repair is
  needed. 1,941 animals, 18 species, five mammalian orders; Breeding 175 /
  Zoo 33 / Wild 31, with 11 of 18 species in at least two arms.
  Not selection on the outcome: 125 of 239 library columns and 19 of 102
  virus rows are entirely zero, which a detections-only matrix cannot show.
  Its floor is **stated** rather than inferred — the sheet is named
  `Table S2 virus_RPM (RPM>=10)`. Its axis is captivity, not urbanisation,
  so it supports an agricultural-versus-wild contrast, a *different*
  estimand from Xiang's settlement-versus-greenspace.
- **`sieve bibliography`** — writes a Word study list from the screening
  registry, or from bare DOIs and PMCIDs, for collaborators who should not
  have to read YAML. References from Crossref, abstracts from Europe PMC,
  method sentences quoted from the abstract, and the curated screening note.
  Numbers counted from a deposit are printed plainly; numbers pattern-matched
  out of an abstract are printed in orange and suffixed `CHECK`. Where
  retrieval failed the document says what is missing rather than leaving a
  plausible gap. `--offline` uses only the registry's own fields.
- A `sample_size` field on nine registry candidates, holding the count and
  where it came from.
- `python-docx` in `requirements.txt`, as an optional dependency: only
  `sieve bibliography` needs it, and it reports its absence rather than
  failing late.
- Three further candidates in `config/screening_candidates.yaml`, found by a
  second survey on 2026-12-18 that widened the search past urban rats:
  **Cambodia** (Guillebaud et al. 2026, *Microbiol Spectr*) — retrieved and
  read, `verified_suitable` at habitat-stratum grain, 750 rodents over
  urban/semi-urban/rural interfaces with stated denominators for three virus
  genera; **Shandong** (Sun et al. 2024, *China CDC Weekly*) and
  **Madagascar THAIV** (Raharinosy et al. 2018) — both `reachable`, neither
  screened.
- A "Why there is only one" section in `docs/DATA_SOURCES.md` separating
  **tier 1** (library grain, habitat on the library — Xiang 2026 alone, with
  He et al. 2022 the one untested route to a second) from **tier 2**
  (aggregate grain, positives over a denominator — the One Health review,
  Cambodia, possibly Shandong). The tiers are not exchangeable units and must
  not be concatenated into one likelihood or one study count.

### Changed
- Xiang et al. 2026 now carries its full title, DOI, author list, volume and
  page in the registry; it is the primary dataset and will be cited.
- The surveyed-literature table was stale on three rows: Guangzhou is
  `verified_unsuitable` (not `reachable`) and Helsinki is `blocked` (not
  `reachable`), both settled on 2026-12-17.

### Known limitation
- `sieve screen` returns `annotation_only` for Cambodia's Table 1, which is a
  genuine denominator table. The `denominator_table` layout looks for a
  denominator *column*; Cambodia states its denominators in the column
  headers (`Urban (n=304)`) of a habitat cross-tab. Cross-tabs of this shape
  are not yet detected.

### Added
- **`sieve build-xin`** — a canonical-table builder for the Xin et al. 2025
  Guangdong deposit, reading the article's Supplementary Tables 2 and 4 rather
  than the GitHub repo. Table 4 is keyed by LIBRARY (76 pathogens x 1,168)
  where the repo's `fig2_RPM_Table.csv` is keyed by animal (x 653), and the
  library is the modelling unit. Produces 2,408 x 77 = 185,416 cells: 1,485
  positive, 88,451 negative and 95,480 **unassessable**.
- The 1,240 libraries absent from the published matrix are `unassessable`, not
  negative. The paper states no exclusion rule; it is not a depth cut (the
  retained and excluded libraries have overlapping depth distributions) and
  not selection on the outcome (197 retained libraries are all-zero). Reading
  them as tested-and-absent would add ~95,000 fabricated negatives and nothing
  downstream would look wrong.
- Every site in that dataset is habitat `unknown`, recorded as a fact rather
  than a gap: both arms were trapped at the same localities, so no spatial
  join can recover the label. The builder's diagnostics say so, and the
  quantify ledger shows the dataset contributing 0 cells to the contrast.
- **`sieve harmonize-available <dirs> [--combine]`** — finds every suitable
  deposit under the given directories, runs its builder, and reports per
  dataset how many cells it contributes AND whether it can reach the primary
  contrast at all. Those are separate numbers because the two datasets fail in
  opposite directions, and one combined cell count would read as a single
  large study.
- `--combine` concatenates the canonical tables (IDs are namespaced by
  dataset, so the union is mechanically safe) and states plainly which part of
  it is inert for the estimand. End to end: 187,796 cells harmonized, 703
  entering the likelihood, from 37 libraries and 19 lineage units, with every
  step between a named ledger line.

### Changed
- `guangzhou_rodent_shrew` is `verified_unsuitable`: all 13 supplementary
  tables retrieved via Elsevier's CDN after Europe PMC's endpoints truncated
  and 500'd. Table S2 has real cells (17 x 12 families, 66.7% explicit zeros,
  with depth and an urbanisation axis) but a row is a location x species
  group, so the model's unit does not exist in it.
- `helsinki_brown_rats` is `blocked`: Cloudflare interstitial at the journal,
  504 then 500 at Europe PMC, viewer page at PMC. Fully open access, so this
  is bot handling rather than licensing — save the tables from a browser and
  screen them. Challenges are not worked around.

### Added
- **A second shape that satisfies constraint 2: the denominator table.** A row
  reading "k of n tested were positive" states its negatives as `n - k`, so
  they are arithmetic rather than inferred. The screener previously filed such
  tables as annotation and discarded them. `classify_layout` now returns
  `denominator_table`, checked before the long/wide tests because a
  denominator is the stronger signal; a derived `Prevalence (%)` column is
  explicitly not treated as the numerator, and a table reporting more
  positives than animals tested is `undetermined` rather than silently
  yielding a manufactured negative count.
- Every `suitable` verdict on that shape carries a GRAIN WARNING: a row is a
  published study, not a library x lineage cell, so those rows belong in a
  prior or an external check and must never be stacked into the same
  likelihood as library-level rows.
- The screener reads JATS `.xml` full text, pulling tables out of
  `<table-wrap>` elements. A systematic review's evidence often sits in the
  article's own tables with no supplement to download — Europe PMC reports
  "has supplement: no" for the one registered here.
- Surveyed the urban-rat literature and recorded the result in
  `docs/DATA_SOURCES.md` ("The urban-rat literature, surveyed"). Two new
  registry entries: the One Health systematic review of viral pathogens in
  urban rats (70 studies, 145 country-study-virus rows, 40 of them zero
  positives out of a stated denominator) and the Helsinki brown rat panel.
  Urban rat studies are plentiful; urban rat studies with a comparison arm
  are not, because a study designed to describe city rats has no reason to
  trap outside the city.

### Changed
- `suburban_city_rodents` is now `verified_unsuitable`, screened rather than
  assumed: its supplement is seven sheets and every one is annotation.

### Changed
- **The project is now called Sieve** (was EvoNexus). The Python package is
  `sieve`, the CLI entry point is `sieve`, and `scripts/evonexus/` moved to
  `scripts/sieve/`. The name is the method: successive meshes that keep only
  what survives standardization. Logo added to the README, light and dark.
- **The primary dataset is now rodents, not bats.** BtCN-Virome (Yan et al.
  2025) was retrieved and inspected: its entire ecological metadata is three
  text files of 98 pool-tissue rows whose response is a single aggregate viral
  count. No library x lineage detections, no per-library depth, no habitat
  label. It cannot support a three-state detection model, and is retained in
  the registry as `enabled: false` with the finding recorded rather than
  deleted. The primary dataset is Xin et al. 2025 (Nat Commun 16:11299):
  2,408 unpooled per-tissue libraries and a published 76 x 653 detection
  matrix in which 97.7% of cells are explicit zeros. See `docs/DATA_SOURCES.md`.
- **Habitat is now three categories, and the contrast pair is configurable.**
  `settlement` / `agricultural` / `wild`, with the primary pair set by
  `habitat_contrast` in `config/viral_filters.yaml`. Xin et al. distinguishes
  residential from agricultural land; both are human-modified, so that pairing
  estimates a human-modification gradient and NOT a settlement-versus-wild
  difference. Previously `quantify/matrix.py` hard-coded the pair, which would
  have dropped every agricultural library as "unclassified" without comment.
- Host prose throughout the pipeline is taxon-neutral; "bat" now appears only
  in the two files that document why the dataset changed.
- CI runs the test profile through the real Nextflow DAG on both the declared
  minimum (23.10.1) and the current stable release, and asserts the shape of
  the published tree. Previously it only ran `nextflow run . --help` on the
  pinned minimum, which is why none of the above was caught.
- Dropped `INVENTORY_SOURCES` and `BUILD_REFERENCE`: acquisition already
  writes the inventory, and the viral catalog is harmonization's
  `processed/viruses.*`.
- Manuscript prose is no longer tracked (`manuscript/` is ignored). The last
  tracked revision remains in history.

### Added
- Screened the Wuhan/Shenzhen megacities rodent dataset (Comms Biol 2026),
  RAR included. Best design found — a genuine non-urban arm, two host species
  in both, per-library depth and pool size — and `OTUtable.xlsx` is a real
  detection matrix, 56 x 35 at 93.4% explicit zeros. It is still unusable: its
  56 rows are exactly the 56 libraries that had at least one detection, so the
  row set is selected on the response.
- **The Wuhan/Shenzhen repair is settled, and the dataset is usable.** The
  paper's Results state that "Among the 68 libraries analyzed, 56 libraries
  contained vertebrate-associated viruses"; the Methods run the pipeline for
  each library, perform no rarefaction or subsampling to equalize depth, and
  describe no exclusion rule. The 12 libraries missing from `OTUtable.xlsx`
  are therefore true all-zero rows and the matrix reconstructs to 68 x 35.
  New registry status `suitable_after_repair`, with a `repair:` block naming
  the target file, the action, the 12 library IDs and the sentence that
  justifies them — a reconstruction that is reproducible and attributable
  rather than re-derived by hand each time. A test refuses the status unless
  all three fields are present. The screener still calls the deposited file
  unsuitable, which is correct: the suitability is in the repair, not the file.
- **`sieve build-xiang` turns the Wuhan/Shenzhen deposit into canonical tables**
  (`scripts/sieve/harmonize/xiang2026.py`). It applies the documented repair —
  restoring the 12 omitted all-zero rows to give 68 x 35 — reading the library
  IDs from `config/screening_candidates.yaml` so the registry stays the record
  of what was done, and refusing to run if the deposit has changed such that
  those rows are already present. Nothing becomes `unassessable`: the paper
  states all 68 libraries were analyzed, so every cell has a response.
  The output goes straight into `sieve.quantify.matrix.build_analysis_frame`.
- **Mixed-habitat pools become `unknown`, never a majority habitat.** 23 of the
  68 libraries draw animals from more than one habitat category, because
  pooling was by species x geography x year. A majority vote would attach a
  label to a library whose own animals partly contradict it. Those libraries
  leave through the ordinary unknown-habitat path instead, and per-library
  purity is recorded in the diagnostics.
- The builder reports which habitat pairs a dataset can actually support, and
  whether the configured one is among them. Wuhan/Shenzhen has no wild arm, so
  left on the shipped default it would have produced an empty contrast rather
  than an error. `config/viral_filters.yaml` documents settlement vs greenspace
  as the pair for that dataset without changing the shipped default, and says
  why settlement vs industrial — better powered at 38 libraries — belongs in a
  sensitivity analysis instead.
- **Measured both candidate datasets against each other** (`docs/DATA_SOURCES.md`,
  "Which dataset should be primary"). They fail in opposite places. Xin et al.
  has the right unit — 1,168 unpooled tissue libraries in Supplementary Table 4,
  98.35% explicit zeros, 197 all-zero columns — but publishes no habitat label
  at any level, and the label cannot be reconstructed: both arms were trapped at
  the same localities, so they share a coordinate. Xiang et al. has a real
  per-animal habitat on 8 levels, but pooled by species x geography x year
  rather than by habitat, so 23 of its 68 libraries mix habitats and the usable
  design is 36 libraries over 578 animals.
- Two Xin findings that stand regardless of which becomes primary: its
  Supplementary Table 4 is keyed by library rather than by animal, making it a
  better matrix than the configured `fig2_RPM_Table.csv` (1,168 libraries vs
  653 animals); and per-library depth is published in Supplementary Table 2,
  so SRA RunInfo is not needed for it. The 1,240 libraries absent from the
  matrix are `unassessable` — the exclusion rule is unstated, is not a depth
  cut, and is not selection on the outcome.
- Corrected the Wuhan/Shenzhen animal count to 1,072. The 1,073rd row of
  Supplementary data 1 is a footnote, not an animal; the paper was right.
- The screener now detects selection on the outcome. In a sparse matrix, no
  row and no column being entirely zero means the samples were probably chosen
  for having a hit. Caught the case above, which a zero-rate test alone passed
  as suitable.
- **Constraint-2 screener** (`sieve screen`, `sieve scan`). Answers one
  question mechanically: does a candidate table distinguish a tested-and-absent
  cell from a never-tested one? Reports layout, explicit-zero fraction and
  which covariates are present, and refuses to guess when a low zero rate
  suggests a filtered subset rather than a full matrix. `sieve scan` drives it
  across `config/screening_candidates.yaml`, keeping each deposit in its own
  directory with a checksum, and screens a known-suitable and known-unsuitable
  control on every run so a regression in the screener is visible.
  It reproduces the BtCN-Virome finding without being told the answer.
- `config/screening_candidates.yaml`: the urban rodent dataset survey, with
  the reason each candidate was accepted or rejected recorded next to it.
- **A3 feasibility audit** (`scripts/sieve/evolution/audit.py`). A prespecified
  Path A / Path B rule evaluated *before* any selection test, so that the
  decision to run selection analyses is not made after seeing their results.
  Emits `a3_audit.parquet`, `.json` and `.md`, and the verdict is carried into
  the Figure 4 legend and Table S4. Documented as 7b in
  `docs/STATISTICAL_METHODS.md`.
- `github_repo` acquisition handler. Resolves and records the commit SHA
  before downloading, and warns when `ref` is a moving branch.
- `config/genbank_queries.txt`, populated from the 76 pathogens actually
  present in the rodent dataset. Every query was validated against NCBI before
  being committed; four draft taxids were wrong, one of them resolving to a
  soil bacterium rather than Arteriviridae.
- `Hantaviridae`, `Arenaviridae`, `Sedoreoviridae` and `Spinareoviridae` added
  to the eligible families. *Orthohantavirus seoulense* is among the most
  significant rodent-borne zoonoses and was previously excluded from the model
  before it could reach the likelihood.

### Fixed
- The scan stored bot-challenge pages as if they were data. PMC serves a
  reCAPTCHA page under the requested data filename; it was saved as
  `.xlsx` and reported downstream as "could not parse", which reads as a
  problem with the dataset rather than with reaching it. HTML served in place
  of a data file is now detected, discarded and reported as blocked.
- `7z` lists RAR5 members and then writes every one as zero bytes when it
  lacks the codec, with an exit status that does not reveal it. Archive
  expansion now inspects the output, raises `ArchiveError`, and removes the
  half-written directory so empty files are never screened.
- The GenBank queries file was fed directly to `efetch?id=`, so only literal
  accessions could ever resolve and `genbank_search` was never called. Lines
  are now classified as accession ranges, accessions or Entrez queries, and
  queries are resolved to UIDs first, so the run record states how many records
  each line matched. A query that reaches `retmax_per_query` is flagged as
  truncated, since esearch does not return a random sample and a capped result
  is a biased subset rather than a smaller one.
- `a3_verdict()` returned a DataFrame nested inside an otherwise
  JSON-serializable dict; it now returns `(verdict, table)`.
- Host breadth counted `"mixed"` and `"unknown"` as distinct host species.
- Nextflow strict syntax (25.10+). The pipeline failed to compile on current
  releases: `include` inside a workflow body, `return` in a workflow, and
  `workflow.onComplete` as a script-level statement are all rejected by the
  new parser. Handlers moved to `nextflow.config`, includes to script level,
  and the workflow modes became an if/else chain.
- Publishing contract. Every process wrote into a stage-named directory *and*
  published to `outdir/<stage>`, producing `results/acquisition/acquisition/`.
  Processes now publish to `outdir` itself.
- `HARMONIZE_METADATA` emitted a list of files where every downstream stage
  expects a directory, so `--processed-dir` received nine filenames.
- PyMC path: `pm.Deterministic` cannot share a name with its dimension label,
  which made every varying-effect model fail under the NUTS engine. This was
  the first end-to-end execution of that path.
- Connectivity and cross-validation now report a missing posterior as a
  documented absence instead of being guarded by a Groovy `when:` expression
  that could not be evaluated.
- Removed config selectors for processes that do not exist
  (`ALIGN_SEQUENCES`, `INFER_PHYLOGENY`, `TEST_SELECTION`); the evolutionary
  tools all run inside `RUN_EVOLUTION`.

## [0.1.0] — 2026-11-08

First working pipeline.

### Added
- Nextflow DSL2 pipeline with `test`, `laptop`, `processed`, `full`,
  `evolution` and `manuscript` profiles, plus `docker`, `singularity`, `conda`
  and `hpc` execution profiles.
- Acquisition of the BtCN-Virome Figshare deposit, SRA RunInfo for
  PRJNA862267, PRJNA997461 and PRJNA929070, and GenBank homologs, with a
  permanent manifest (identifiers, URLs, retrieval dates, checksums, versions).
- Source inventory reporting real table headers, dtypes and missingness, and
  stating which pipeline prerequisites the deposit actually meets.
- Metadata harmonization to a canonical schema with a crosswalk, refusing to
  run until a human approves the column mapping.
- Seven mandatory data gates (G1–G7); a critical failure stops the primary
  habitat analysis and emits an explanatory QC report.
- Library × lineage response matrix distinguishing positives, assay-tested
  negatives and unassessable cells.
- Hierarchical Bayesian detection model M0–M5 with PyMC/NUTS, plus a
  self-contained Pólya-Gamma Gibbs engine with interweaved centered and
  non-centered scale updates for environments without PyMC.
- Posterior standardization of the settlement-versus-wild estimand,
  per-family and per-host strata, and sensitivity across priors, lineage
  resolutions and sample restrictions.
- Posterior cross-host connectivity with a marginal null (no host × family
  interaction) and a sampling-preserving permutation null.
- Held-out site and region cross-validation that integrates over unseen
  random effects, with calibration curves and proper scoring rules.
- Evolutionary subworkflow (MAFFT, IQ-TREE 2, HyPhy) with eligibility gates
  that produce documented exclusions rather than misleading numbers.
- Automated Figures 1–5, Tables 1–4 and Supplementary 1–5 with generated
  legends; unavailable analyses are emitted as "NOT GENERATED".
- 59 unit and integration tests, and GitHub Actions CI.
