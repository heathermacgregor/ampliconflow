# Changelog

All notable changes to this project are documented here.
Format follows Keep a Changelog; versioning follows SemVer.

## [Unreleased]

### Fixed
- The feature stages now record which reads they read, and the choice no longer depends on
  whether a run was resumed. The merge rate was held only in memory, so a run that skipped the
  merge fell back to trimmed reads while a fresh run used merged reads: PRJDB37667 gave 7,669
  ASVs from 279-base trimmed reads on one attempt and 370 from 443-base merged reads on another.
  The rate is written beside the merged file, measured from the files when it is missing, and
  the manifest records `feature_inputs` with the input used and the merge rate that decided it.
- The plain-language report skips `qc_` and `run_` columns as study factors, labels Aitchison,
  Bray-Curtis and Jaccard by name, and marks pipeline diagnostics in the column inventory. The
  regression test checks that each metadata column keeps its own element.
- `publish` keys each run's QC payload by the run accession from the manifest, not by the
  report file stem. A run built from `SRR1.trimmed.fastq.gz` has `SRR1.trimmed.json` on disk and
  `SRR1` in the table, so every lookup missed and a study whose six runs all passed QC was
  refused with "qc_pass_rate (0/6 passed, floor=0.9)".
- The post-release QC no longer converts a hole to a number. `float(None)` in
  `qc_trim_reads` stopped the whole check set on a release with no trim record; the numeric
  columns now share one converter that skips None, NaN, blanks and booleans.
- A primer may name a region only when it is anchored in at least 10 percent of the reads
  examined. On PRJNA1288356, U341F and Bakt_341F hit 0.9 percent of reads with one mismatch and
  no exact match, and that labelled two runs V3 while the alignment span could anchor nothing:
  a fake region group from noise. The full primer list stays on the report, and the verdict says
  which names the region call ignored.
- The cohort note now counts the tables the pipeline will build and states when a region split
  was refused, instead of reporting the raw method keys. PRJNA1288356 said "6 runs in 2 method
  group(s)" while it built one table.
- Sample names no longer keep a pipeline stage suffix. Feeding trimmed reads back into `run`
  turned `SRR34420672` into `SRR34420672.trimmed`, and that string reached the count table as a
  column name. `.trimmed`, `.merged`, `.filt`, `.filtered` and `.merge` are now stripped after
  the sequence suffix.
- Region-based table splitting no longer lets one declared region outvote the counts. Any run
  with a declared subfragment used to justify a split, so a study with eight declared V4 runs and
  three inferred V5 runs became two tables. Across the 2090 releases on Lawrencium, 843 carried
  more than one region group for one marker and 749 carried a group of three runs or fewer. A
  split now needs two declared regions, or every group large enough to compare. The cohort
  report also lists the tables the pipeline will build, not the raw method keys, so a report can
  no longer say "one table is kept" while showing two groups.
- The network analysis reported the module count under the key `modularity`, so a 100 node
  graph with 10 communities printed "modularity: 10". It now reports `modules` as the count and
  `modularity` as Q, computed with networkx over the communities. Caught on PRJEB52689, where
  the corrected Q is 0.958 over 47 disconnected components: the note now says that a graph in
  47 pieces has a high Q because each piece is its own community, not because it is modular.
- The DADA2 denoise now writes `denoise.log` beside the run as it works. Before this, the
  engine's output went into a pipe and appeared only if the stage failed, so a ninety minute
  denoise and a hung one looked the same from outside. `engines.run_streamed` writes each line
  through, flushes it, and keeps the last 200 kB for the error message. A failure now names the
  log and quotes its tail.
- DADA2 truncation is now chosen per feature table, not per run. DADA2 compares exact
  sequences across samples, so six runs truncated at 163, 142, 199, 100, 280 and 116 bases
  produced 38,234 ASVs whose lengths were exactly those six values and nothing else: six ASV
  sets stacked, with nothing shared between samples. The table now takes the shortest length the
  runs ask for when they agree within 20 percent of their median, and no truncation when they
  disagree by more, because a shared minimum would then cut every sample to fit the worst one.
  The method, the per-run lengths, the median, the spread and the alternatives that lost are
  recorded in `processing.truncation`, and the release states which method produced the table.

### Added
- `analyse` runs the tests at two levels: ASV and genus. Each result carries its level, the
  numbers report labels it, and the plain report gives each level its own section and tab, with
  its own figures under `figures/` and `figures_genus/`.
- Figures are drawn per metadata column: each alpha element gets that column's four panels and
  each beta element gets that column's three PCoA panels, instead of one shared picture repeated
  under every heading.
- The plain-language report now starts with the column inventory: every metadata column, its
  type, its range or distinct count, and its coverage. Alpha diversity gets one element per
  grouping column, with a statement per metric and whether the groups differ after correction.
  Rarefaction groups the samples into flattened and still-rising curves. Beta diversity gets one
  element per column with a statement per distance. The remaining analyses no longer say only
  that they ran: phylogeny, RMT, both networks, clustering, DMM, dominance, posthoc, alpha
  against depth and differential abundance each state what the result means.
- `analyse` writes `plain_report.md` and `plain_report.html` beside the numbers: one block per
  analysis with the figure, a plain-language reading of the result, and the caveat that limits
  it. The reading is generated from the result objects, so it cannot drift from the numbers.
  R2 is explained before p, a small effect with a small p is called detectable and not material,
  and a skipped analysis states its reason.
- `analyse` writes `analysis/quality_tags.json`: for each metric the value, the anchor, the
  stratum, the rule, and a verdict. Depth floors are per amplicon and biomass class (V4 high
  biomass 10k, V3-V4 15k, low biomass 5k, full length 5k); Good's coverage warns below 0.90 and
  passes at 0.95; off-target above 1 percent warns; genus assignment passes at 70 percent and
  warns at 60; richness, Shannon and sparsity are reported but never compared across strata,
  which is what the rule field states.
- `--metadata-key` names the column the sheet is matched on. Without it the first accession
  column the sheet and the release share is used; with it, any column that both sides carry
  works, and a column the release does not have is refused with the list of usable ones.
- `ampflow publish --metadata sheet.tsv` merges a hand-collected metadata table into the
  release samples, matched on `sample_accession`, `biosample_accession`, `run_accession` or
  `sample_alias`. Columns that do not exist are added, empty cells are filled, and the merge is
  recorded in the manifest under `manual_metadata` with the row count, the matched and unmatched
  rows, the columns added, the key used and the file hash. The sheet itself is copied into
  `metadata/manual/` so the release keeps its own evidence.
- Numeric metadata is banded for the grouped tests: `<name>_group` cuts each measurement into
  low/high below twelve samples and low/middle/high above, with the band edges kept for the
  report. A metal concentration with one value per sample was six levels of one sample, which
  every grouping gate refused.
- PERMANOVA also fits each numeric column as a continuous predictor (McArdle and Anderson),
  reporting R2 and a permutation p beside the factor rows with `type: continuous`. This is the
  test the metal studies could not run: a concentration is a measurement, not a category.
- The manual is four sections: Install, User Guide, API, Examples, plus a More section with
  Getting Started, Glossary, FAQ, About and Version history. The theme is pydata-sphinx-theme,
  which gives the top navbar, the page outline on the right and the More dropdown that the
  scikit-learn manual uses.
- The landing page routes by reader question, in the style of the QIIME 2 manual, and the guide
  is grouped as tutorials, how-to guides, reference and explanation. A new explanation page
  gives the ideas behind the pipeline without repeating a command. Design decisions sit in expandable
  dropdowns inside the page they explain, next to the stage they affect, rather than in a separate
  design tree. Every page uses Simplified Technical English and the scikit-learn layout.
- `downstream.postqc`: a post-release QC that reads the release, not the run directory, and
  runs before every analysis. Checks the matrix, per-sample depth, taxonomy coverage, organelle
  and contaminant markers, per-run primer trimming and read source, the sample index, checksums,
  usable grouping columns and marker consistency. `not_recorded` is a warning, never a pass, so a
  release built before a field existed says what it cannot answer. `ampflow qc-release` applies it
  retroactively to any release and writes `qc_report.md`/`qc_report.json` beside it; `ampflow
  analyse` runs it first and prints the section at the top of the analysis report.
- QC now records the trim stage on every path, not only when it ran. `trim_decision` carries a
  status (`trimmed`, `trimmed_residual`, `trimmed_unvalidated`, `not_needed`, `skipped_existing`,
  `skipped_disabled`, `failed`), a reason, the reads and bases changed and the residual primer
  rate. Runs carry `read_source` and the trim fields, so a release says which runs were built
  from raw reads and why, without opening the run directory. The run manifest records
  `read_inputs`, one path per run, because the study-level `mixed` label could not answer it.
  This was found on PRJEB73799: 109 runs with primers present had no trim record at all, and
  nothing in the release distinguished that from a deliberate skip.
- PERMANOVA is now stratified: where a release records a preparation batch, every factor is
  also permuted within that batch and `p_within_batch` travels beside the plain p, so batch
  structure cannot be read as biology. `qc_`, `run_` and instrument columns are marked as
  diagnostics in the report and greyed in the effect panel, with a note when one explains more
  than a study factor.
- `downstream.registry`: analysis `permanova`, PERMANOVA R2 and permutation p for every usable
  grouping factor against Aitchison, Bray-Curtis and Jaccard, because significance without an
  effect size is the common failure at large n. Equivalent splits under different column names
  are collapsed, and a bookkeeping column that explains more than the biological factor raises a
  confounding note in the report.
- `downstream.plots.effect_panel`: the effect-size chart, one row per factor and one marker per
  metric, Anderson's 0.01, 0.06 and 0.14 thresholds drawn and hollow markers for p at or above
  0.05.
- One square PCoA panel per beta metric, Aitchison plus Bray-Curtis plus Jaccard, rather than a
  single panel that hides which distance produced the separation.
- Reports expand nested results, so a PERMANOVA table reads as rows rather than one long line.
- `ampflow.downstream.figstyle`: the house figure style as tokens and SVG primitives, a haloed
  text, a boxed panel, a title centred over the panel and wrapped rather than clipped, and a key
  that measures its columns before the canvas is cut so it cannot run off the page.
- `ampflow.downstream.plots`: the alpha violin and jitter panels, the square PCoA panel with equal
  axis scales and explained variance on both axes, the stacked composition panel whose bars sum to
  one, and the rarefaction panel, all from the primitives and none needing a plotting stack.
- `ampflow.downstream.render`: one call renders the panels a release supports from its own counts
  and metadata, states the depth the alpha panels were rarefied to, prefers a biological grouping
  column over pipeline bookkeeping, and names the panels it cannot draw with the reason.
- `ampflow analyse` writes `analysis/figures/*.svg` beside the report; `--no-figures` writes the
  report alone. A release now describes itself without a second repository.
- `ampflow.downstream.figures`: the plotting set as plain SVG, a 100 per cent stacked bar, a
  correlation heatmap, a metadata pairplot and a coordinate plot that states it has no basemap,
  replacing the legacy's matplotlib and plotly figures.
- `ampflow.downstream.report`: one self-contained HTML report with overview, rarefaction,
  ordination, composition, statistics, the phylogenetic verdict and the files written.
- `ampflow.downstream.spatial`: Moran's I with inverse-distance or k-nearest weights and a
  permutation p, a variogram over distance bins, and a gradient response, all from the sample
  coordinates, replacing the legacy's plotted spatial screens.
- `ampflow.downstream.abundance`: differential abundance by Wilcoxon rank-sum or a centred
  log-ratio Welch test with one correction door, feature ranking by mean, prevalence or variance,
  and power or required n by the normal approximation. The five R-backed methods, ANCOM-BC, DESeq2,
  ALDEx2, LinDA and corncob, answer that they are a gap rather than a negative result.
- `ampflow.downstream.phylogenetic`: a minimal Newick parser, tree pruning that keeps the root stem,
  Faith's phylogenetic diversity, and unweighted and weighted UniFrac with the phylogenetic
  covariance, all without scikit-bio. FastTree and SEPP stay external tools detected at runtime.
  Phylogenetic entropy is marked pending rather than guessed.
- `ampflow.downstream.signal`: Pagel's lambda by maximum likelihood with a likelihood ratio and a
  permutation p, and Blomberg's K as the ratio of plain to phylogenetic mean squared error with its
  own permutation p, replacing the legacy's R-backed path.
- `ampflow.downstream.community`: community state typing on centred log-ratio values, with k chosen
  by a silhouette coefficient computed from one distance matrix, and a batch-bias audit that
  reports the adjusted Rand index of the states against the batch, a permutation p, the
  state-by-batch composition and a verdict.
- `ampflow.downstream.effects`: the effect-size family (Cohen's d, Hedges' g, Glass's delta,
  Cliff's delta, log2 fold change) with the legacy's threshold words, a per-feature screen against
  a metadata grouping with one correction door, and variance partitioning that reports each
  variable's R2 alone and uniquely.
- `downstream.stats`: Holm and Benjamini-Yekutieli join Benjamini-Hochberg behind one
  `multiple_testing` dispatcher.
- `ampflow.downstream.network`: co-occurrence networks along the legacy `diversity/network.py`
  pipeline, normalisation to 10,000 counts then log1p, the hundred most abundant features, Spearman
  with p values, Benjamini-Hochberg across the pairs, signed edges weighted by the correlation, and
  the graph's structure reported as size, sign split, density, components, communities and hubs,
  written as GML plus an edge table. Adds scipy and networkx to the `downstream` extra, which are
  the efficient tools for the p values and the graph metrics.
- The earlier stub `stats.correlation_network` is merged into that module and removed.
- `ampflow.downstream.ordination`: constrained ordination and trajectories from the legacy
  `diversity/beta/ordination.py`. RDA with constrained and total inertia, adjusted R2, F and a
  permutation p; CCA by chi-square weighted SVD, so no scipy for the generalised eigenproblem; and
  a trajectory that follows group centroids through an ordination and reports step lengths, path
  length, displacement and straightness.
- `ampflow.downstream.stats`: the permutation statistics the legacy corrected its beta-diversity
  results with, in numpy and without scikit-bio or joblib: PERMANOVA, PERMDISP, Mantel, and
  Benjamini-Hochberg with an optional stratum. Also a rank-correlation co-occurrence network on
  centred log-ratio values with a prevalence floor and an edge cap, and a distance-decay test from
  the sample coordinates. Each refuses with a stated reason when the data cannot support it.
- `ampflow analyze`, extended to the rest of the legacy downstream surface: Faith's phylogenetic
  diversity from a Newick tree beside the table (with the reason recorded when there is none), the
  full Bray-Curtis distance matrix in `beta_distance.tsv`, and labelled SVG figures with axes for
  the PCoA scatter, per-sample alpha diversity and the rarefaction curve, which now carries its
  p10/p90 band. UniFrac stays unimplemented, as it was in the legacy despite the docstring.
- `ampflow analyze`: diversity, ordination and figures from a released count table. Per-sample
  observed richness, Shannon, Simpson, Pielou evenness and Chao1; a rarefaction curve with the
  spread across samples; a Bray-Curtis PCoA with explained variance per axis; read share by
  taxonomy rank; and an `analysis.json` plus flat TSVs and two SVG figures beside the table. It
  reads both the wide run table and the sparse table a release carries, and the `downstream`
  extra now needs only numpy and pyarrow. Adapted from the legacy
  `workflow_16s/downstream_pipeline.py`, which required anndata, scikit-bio and matplotlib.
- `tools/release_status.py` and `tools/lawrencium-releases.sh`: the release ledger. Counts
  releases by walking the release root (a directory holding `summary.json`), collapses the
  `-YYYYMMDD` suffix so dated copies of one study count once, reports quarantined copies under
  `_stale-*` in their own bucket, and prints a study whose only copy is quarantined as STRANDED.
  `--restore-quarantine` and `--prune-quarantine` are dry runs until `--apply`; restore runs
  first, and prune only touches directories inside `_stale-*`. The failure section uses
  `sacct -X`, splits FAILED into gate-refused versus crashed by reading each task's own log
  tail, and names the failed studies with no release.

## [0.1.0] - 2026-09-14

First release: the end-to-end pipeline, the release contract, and the quality gate.

Highlights: `find` (ENA/SRA discovery), raw-first ingest, the QC checkers and gate, trimming
(including opt-in quality trimming), merging, the vsearch and DADA2 feature backends, taxonomy,
`enrich publications` (paper linkage with full-text and web fallbacks), and `publish` with a
release-level quality gate (chimera rate, taxonomy classified, depth floor, comparability
reference, per-run warnings surfaced).

### Added
- `ampflow import-h5ad`: convert a legacy `workflow_16s` per-study h5ad (obs = runs with
  portal metadata, var = a `Taxon` string, a `Confidence` and the representative
  `sequence`, X = counts) into the run-directory layout `publish` reads. The imported
  manifest names the real producer, so a legacy release says so.
- `write_release` carries `producer` into the release manifest and summary, and fills the
  run's `target_gene`/`region` from the run table when no verdict supplies them (an
  imported table has no verdicts). The sequences file is only written when the table
  carries sequences.
- `table.qiime_taxonomy`: a QIIME/GreenGenes `d__Bacteria; p__...` string as sintax.

- `ampflow validate-release <dir>`: check a release against the contract (manifest fields,
  file hashes and sizes, checksums, download paths, parquet columns, allowed `geo_source`
  values, counts against the tables). `write_release` runs the same check before returning,
  so a broken release is never handed on.
- `models.RunManifest.dataset_id`: the release name, defaulting to the study accession. The
  legacy importer derives it from the file name (`<study>-<region>`, disambiguated by layout
  when two files in the directory collide) and keeps `study_accession` separate, because one
  ENA study can be processed as several independent sets.
- `storage.formats.sha256_file`: one hash implementation for publisher and validator.

- `ampflow enrich publications <accession> [--title T] [--limit N] [--full-text]`: find the
  papers a study's data was published in. An accession is not a publication key, so the
  study title (as ENA carries it) is the reliable path: Europe PMC first, PubMed as the
  fallback, deduplicated by DOI. Every response is cached and kept raw with its URL, date
  and sha256; a source that is down is reported and does not stop the search. The result is
  written to `<root>/publications/<accession>.json`.

- The publication path is wired into the release. `extract_protocol` reads what a paper states
  (extraction kit, polymerase, platform, V-region, primers by their snapshot names, PCR
  cycles) and `extract_coordinates` reads the latitude/longitude pairs it prints, each value
  with provenance (source `publication`, the URL, the sha256 of the text). `ampflow enrich
  publications --run-dir DIR` writes `metadata/<study>.enrichment.json`; `write_release` uses
  it as a fallback, a sample with no archive coordinates gets the paper's, recorded as
  `geo_source: publication`, and a run with no verdict gets the paper's primers and region , 
  and the summary and manifest carry the paper (id, doi, title, year) and an `enrichment`
  block saying what came from it.

- The publication fields now come from the methods, not the abstract. The open-access full
  text is read by default (`--no-full-text` skips it), its JATS methods sections are parsed
  (`methods_from_jats`: `sec-type` first, then a heading that reads like methods, never
  results or references), and `Publication.methods` carries them. Extraction runs over the
  methods first and the abstract only fills in, and the artifact records which text answered
  (`text.source` = `full_text` | `abstract` | `title`, with its URL and sha256).

- Two parsing misses the first real paper exposed. GPS printed as degrees/minutes/seconds
  (`35° 58' 28" N 106° 32' 33" W`, PRJNA851447's methods) is now read; before, only decimal
  degrees were, so a paper that gives coordinates that way contributed none. And a primer
  the text spells with the direction first (`515f-R806` for the snapshot's `806R`) is now
  matched. An *alias* the snapshot does not carry (`515f` for `515MCR`) is still not
  guessed, that would be a claim about which sequence a name means.

- Correction to the primer matching. The snapshot does carry 515F, as `U515F` (probeBase
  pB-3751, `GTGCCAGCMGCCGCGGTAA`, forward 515-533), an earlier note here said it did not,
  which was wrong (the check that produced it only looked at names beginning "515"). The
  matcher now normalises the two conventions the snapshot's own names use: direction first
  (`R806` for `806R`) and a dropped universality marker (`515F` for `U515F`). A name in
  none of those forms is still not matched.

- Reading the article, not only its methods. `article_facts` returns what the JATS XML
  holds: the methods, the figure captions, the tables the article carries (label, caption,
  columns, rows), the external links, the supplement pointers and the data-availability
  statement, and names what it did not fetch (`unread`). `Publication.article` carries it,
  the enrichment artifact gains an `article` block, and a coordinate found in a caption is
  marked `source: caption` rather than passing as methods.
- On the PRJNA851447 paper this reads 6 captions, 7 links, 1 supplement pointer and the data
  availability statement, and records `supplementary files (1): not fetched`, the honest gap,
  since that paper's sample table is in the supplement. Its links turn out to be mostly
  software citations, so a link is a link, not proof of a data repository; the reader does not
  claim otherwise.

- The supplementary files are read. Europe PMC serves a ZIP per open-access article, and
  that is where the sample table lives that a paper never put in ENA: `ampflow enrich
  publications` now fetches it (kept raw and hashed, reused offline), recurses into nested
  archives, and reads what it can without a new dependency, XLSX through the format's own
  XML, CSV/TSV through `csv`. Each table keeps its file and sheet, its caption when the sheet
  carries one, and its rows as printed; a table that looks like the sample table says
  `likely_sample_table` instead of claiming the mapping; a PDF is named in `unread` because
  there is no text extractor here.
- On the PRJNA851447 paper the supplement yields 15 files and 6 tables, and `Supp Table 1`
  (12 rows, 9 columns, the initial soils with location, latitude, longitude, altitude, date
  of collection and depth) is flagged as the sample table. Its figure PDF is reported as not
  read. That is the sample metadata outside ENA, arriving as rows.

- Sample by sample. `enrich/linking.py` joins a paper's supplement rows to the study's
  samples, strongest key first: an accession printed in the row, then a label that matches the
  archive's sample title or alias after normalisation (`Neg.DOC.2` is `Neg-DOC-2-Fun`), then
  the coordinates, closest sample winning. A row that names a marker (`bacteria`, `fungi`,
  `16S`, `ITS`) is separated from the other sample of the same community by that marker rather
  than by order, and Excel serial dates are converted. Every match records the key that made
  it; unmatched samples and rows are reported, because a partial link is the honest answer.
- With a run directory, `enrich publications` writes the linked per-sample values into the
  enrichment artifact (`samples`, plus a `link` report). Live on PRJNA851447: 84 of 88 ENA
  samples linked to the supplement's rows, all by the label key; the four left over are the
  samples whose rows the paper prints differently.

### Changed
- The plain report now opens with a narrative: samples and features, the median diversity, how
  many columns separate diversity and which is strongest, which column explains the most beta
  distance and what share, and how many rarefaction curves have flattened. A short "how to read
  this" glossary follows, the column inventory moved to an appendix, and the per-column
  statements are one compact sentence per column instead of three repeated explanations.
- `ampflow publish` takes a pipeline run directory, not an h5ad: it reads the run
  manifest, the feature table under `table/` and (when present) the ingested
  `metadata/<study>.runs.json` / `.samples.json`, and writes the web release contract
  v0.1 (studies/samples/runs/features parquet, `tables/<study>.parquet`, gzipped
  sequences, `summary.json`, `manifest.json`, `checksums.txt`). The count table is keyed
  by run, so runs of one sample are summed before they reach the sample-level tables.
  `--dataset-id` now defaults to the study accession; `--description` added.

### Removed
- `anndata` from the `publish` extra (and from `dev`): the contract forbids h5ad in
  public releases, so nothing reads one any more.

## [0.0.1] - 2026-09-11

First tagged version (`0.0.1`; the package `__version__` is the source of truth). The pipeline runs a study end to end (find -> metadata -> reads ->
table) with an injected engine, driven by a small config layer with machine-aware presets.

### Added
- `ampflow find`: ENA study discovery. A short filter string (`gene=16S region=V4`), a
  capped window by default and `--all` to walk the whole archive by `first_public` slices.
- Geography: `--geo` (a `country` wildcard pushed to ENA) and `--geo-near`/`--radius-km`
  (coordinates fetched, distance measured with haversine).
- `ampflow download` and `run --source ena --download`: one command from a study accession
  to a count table, with md5-verified reads.
- Taxonomy references (`refs/taxonomy.py` + `ampflow refs taxonomy`): GSR V4/V3-V4/full,
  SILVA 138.2, GTDB SSU, with a sintax FASTA and an optional UDB build.

### Fixed
- Study-level ENA ingest: study-scoped rows come from the `search` endpoint (`filereport`
  requires an `accession` parameter and rejects `result=sample`), and the experiment level
  maps to `read_experiment` (`experiment` is not a valid result name). Both were found by
  the first real multi-run study.
- The metadata cache no longer stores an empty body.
- The UDB build uses `--makeudb_usearch`.
- FASTA (not FASTQ) is passed to `--derep_fulllength`; the vsearch binary is no longer
  duplicated in the argv; the sintax bootstrap suffix is stripped.

### Changed
- `src` and `tests` are formatted with `ruff format` so the CI gate passes.


### Added
- Engines interface (`engines/`): `available`, `version` and `require`, with a `Runner`
  seam so the binary is injected and CI needs no engine installed. The vsearch backend
  (`engines/vsearch.py`) builds and runs dereplicate, UNOISE3, cluster, usearch_global
  mapping and sintax taxonomy commands. P1.5, docs/engines-plan.md.
- Sample XML and custom columns: `ENASource.fetch_sample_xml` / `fetch_samples_xml` fetch a
  sample's ENA/BioSample XML (batched: the XML API takes comma-separated accessions), keep
  it raw, and parse the `SAMPLE_ATTRIBUTE` TAG/VALUE pairs. That surfaces the submitted
  custom columns the portal field catalog does not carry (pH, soil type, nitrate, ...),
  which the portal `filereport` rows drop. `metadata.snake` now turns a submitted tag into
  a valid column name ("Soil type" -> `soil_type`). The ENA ingest enriches the sample
  table from that XML, so `ampflow run --source ena` writes the custom columns too.
- Experiment XML (library columns): `ENASource.fetch_experiment_xml` / `fetch_experiments_xml`
  fetch an experiment's XML (batched), keep it raw, and parse the library descriptor
  (name, strategy, source, selection, layout), the library construction protocol, the
  design description, the instrument model and the targeted loci. The ENA ingest merges
  those into the run rows it writes.

### Added
- `ampflow run --source ena <study>` ingests a study from ENA: it fetches the study's
  metadata raw (study, project, sample, experiment, run, submission), keeps every record in
  the raw store, and writes a run table and a sample table with the BioSample attributes
  mapped to our columns. It does not download reads, so the read-level stages (qc, trim,
  merge) are skipped with a note.
- ENA source and a raw metadata store: `sources/raw.py` keeps every fetched record (study,
  project, sample, experiment, run, submission) with its accession, level, URL, fetch date
  and payload hash before any parsing, and `sources/ena.py` fetches those levels from the
  ENA portal and browser XML APIs and parses thin `Study`/`Sample`/`Run` models from the
  records already on disk. The raw-first rule is Rue's (2026-09-10): the raw submission,
  sample and experiment fields are what maps a run to the paper's sample table.
- Metadata layer (`metadata.py`): every run field carries a value, a source, a retrieval
  time and a payload hash. Conflicting values are kept and ranked by the documented source
  order (`FIELD_SOURCES`) instead of being silently resolved; bookkeeping fields are
  dropped; and the pipeline writes a `metadata` section in every run report. The resolved
  platform joins the method cohort key, so cohorts can separate instruments as well as
  genes, regions and primers.
- QC layer (P1): primer detection with anchored, exact and internal rates; 16S identity
  from anchored primers or a conserved-motif signature, chosen automatically; read length
  and quality metrics; read layout classification; orientation and merge sanity; instrument
  inference from headers; chemistry fingerprints from the reads; method cohorts; and a
  pass/warn/fail gate that exits non-zero on failure. `ampflow qc` reports all of it.
- Idempotent trimming with validation: trims only the elements present on each read,
  returns already-trimmed reads unchanged, and fails its own validation if primers survive
  or reads are lost. `ampflow trim`.
- Local discovery (`sources.local`) with mate-aware grouping and capped read counts, plus
  the local end-to-end path: `ampflow run` writes per-run QC reports and a manifest, and
  `ampflow status` reads it back.
- `ampflow publish` converts an h5ad into the web release layout (contract v0.1), and
  `ampflow refs update|info` manages the probeBase primer snapshot.
- Paired-end merging (`ampflow merge`): overlap-based and pure Python on dnaio. Takes the
  longest suffix/prefix overlap within a mismatch budget, keeps the higher-quality base in
  the overlap, and reports pairs, merged, unmerged, the length distribution and the mean
  overlap. The `DRR751721` V3-V4 pair control asserts the merged length against the
  expected amplicon (median 461.5 bp) and that the merged reads still read as 16S.
- Test controls taken from public runs (a mock community, LUCAS, CALeDNA), with the
  expected behaviour of each documented in `docs/qc-controls.md`, and the metadata
  workstream recorded in `docs/metadata-plan.md`. Two synthetic controls (a 2% PhiX
  spike and a degraded-quality copy of the mock), built reproducibly by
  `tools/make_controls.py` and labelled synthetic, close the operations the archive
  cannot supply at fixture size. A real 18S amplicon run (`DRR014055`) is the true
  non-16S negative control, replacing the `test_non16s` file that scored 75.8% and was
  never valid.

### Changed
- `metadata.COLUMN_MAP` extended to the partial-fill fields the ENA column survey
  (`docs/metadata-coverage.md`) named as worth carrying: `altitude` to `altitude_m`,
  `isolation_source`, `sample_title`, `project_name`, and the environment synonyms
  `broad_scale_environmental_context`, `local_environmental_context` and
  `environmental_medium`, all mapping to `environment`. Measurement fields
  (`ph`, `temperature`, `salinity`, `elevation` -> `elevation_m`) are carried when
  present: a 0% row in the survey only means the field was absent from the sampled
  studies, not that ENA never fills it.
- `q30_warn` gate default lowered from 0.80 to 0.70 on control evidence.
- `qc/orientation.py` concatenated-mate detection counts an internal reverse site as a
  junction only when it names a primer the library is seen to use as a reverse primer at
  a read end (anchored in at least `ANCHORED_SHARE` 0.70 of reads). A real primer-bearing
  mate pair was flagged as concatenated in 86% to 100% of reads under the old rule because
  conserved-region primers match the middle of every 16S read; the pair now scores 0.0.

- Local end-to-end (`ampflow run`) now covers a merge stage: when a run has two mates the
  pair is merged into `merged/<accession>.merged.fastq.gz` and the merge stats join the run
  report and manifest. `--no-merge` disables it, and a single-end run is left alone.

### Added (earlier)
- P0 scaffold: package layout, CLI shell (`ampflow`), core models, config,
  source/QC/engine stubs, tests, CI.
