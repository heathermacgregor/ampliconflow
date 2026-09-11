# ampliconflow - design (v1, for review)

A pip-installable, end-to-end amplicon processing pipeline with a built-in
discovery layer. 16S first, extensible to other markers later.

CLI: `ampflow`.

## 1. Purpose and scope

ampliconflow does three things:

1. **find** - query ENA/SRA (live, optionally cached) for studies/samples
   matching a filter (gene, region, environment, geography, dates, platform,
   minimum samples per study), then confirm the biological claims with the QC
   checkers before a study enters a selection.
2. **run** - ingest (local / ENA / SRA) and process a study or selection
   end-to-end: QC labelling, denoise, cluster, taxonomy, feature table.
3. **analyze** - optional downstream: alpha/beta diversity, ordination,
   rarefaction, figures.

Core is pure Python and pip-installable. Heavy engines (vsearch, DADA2/QIIME 2,
cutadapt) are optional extras with runtime detection.

## 2. Non-goals (for now)

- Multi-user platform behaviour (accounts, queues, shared caches). Single-user
  with multi-user-ready seams; a platform layer can wrap this later.
- Markers other than 16S (architecture leaves room: ITS/18S/COI are just more
  target genes + primers + subfragment rules).
- Differential abundance (later opt-in; methods are question-dependent).
- GUI. CLI + machine-readable artifacts only.

## 3. Terminology

- **BioProject** (NCBI, `PRJNA...`) = umbrella record for a project.
- **Study** = the same entity at ENA (`PRJEB...`, `ERP...`) and SRA (`SRP...`);
  cross-referenced 1:1 with BioProjects.
- Hierarchy: project/study -> sample (`SAMEA`/`SAMN`) -> experiment -> run
  (`ERR`/`SRR`/`DRR`). Runs hold reads.
- **Library** = the prepared pool of DNA loaded onto the sequencer, described by its
  preparation attributes: strategy (`AMPLICON`), source, layout (single/paired),
  selection, adapters, primers and, when multiplexed, indexes or barcodes. A library is
  a property of the material, not a container we report on: one library can carry several
  samples, and one sample can appear in several libraries. Archive metadata names these
  attributes `library_*` (`library_strategy`, `library_layout`, `library_source`), which
  is why `LibraryLayout` is an attribute of a run and not an entity.
- **File** = one FASTQ file, meaning one mate of one run (`..._1.fastq.gz`). A paired run
  has two files.
- **Unit of each report.** Read-level QC covers one file (per mate). Run-level reports
  combine the mates of one run. Study-level reports aggregate runs. "Library composition"
  is not a unit we report on; where the QC code says file-level, it means exactly one
  FASTQ file.

## 4. Architecture layers

```
cli            ampflow find | run | analyze | status | cache
  |
catalog        query parsing, metadata prefilter, selection sets
sources        local | ena | sra  (one adapter interface)
qc             gene checker | primer checker | subfragment checker
enrich         publications | environment | geo-from-publication
engines        vsearch | dada2/qiime2 | cutadapt  (optional extras)
core           models, config, io, provenance, reporting
downstream     diversity, ordination, plots   (optional extra)
```

Dependency rule: layers depend downward only. `engines` and `downstream` are
optional at runtime; `core` never imports them.

## 5. Data model (Pydantic v2)

- `Study`: accession, source, title, publication_ids, sample_count, platform.
- `Sample`: accession, study, lat/lon, geo_source (`metadata|publication|none`),
  env fields, attributes.
- `Run`: accession, sample, layout (single/paired), files/urls, read_count.
- `Reads`: local paths or remote handles; format detected.
- `TargetGene` (16S), `Primer` (name, seq, direction), `Subfragment` (V1..V9):
  the three labels attached to every run.
- `QcVerdict`: target_gene, primers, subfragment, confidence, evidence, pass.
- `SelectionSet`: query, matched studies/samples with per-item verdicts,
  provenance, created_at.
- `RunManifest`: stages, cache keys, artifacts, tool versions, exit status.

## 6. Sources (one interface, three adapters)

- `LocalSource`: directory of FASTQ/FASTA + manifest/metadata TSV.
- `ENASource`: ENA portal API by study/BioProject; filereport for runs.
- `SRASource`: NCBI e-utils / SRA toolkit by `PRJNA`/`SRP`. ENA is the primary rail
  (it mirrors most SRA runs); SRA/NCBI fills the gaps the portal does not carry
  (section 7), so it is scheduled later (P3).

All normalize to the same on-disk layout and `Study/Sample/Run` objects, so
nothing downstream knows where data came from. Live queries by default;
optional local cache (default on, `--no-cache` to bypass). Cache = mirror of
fetched metadata, keyed by query + date; never a hidden source of truth.

## 7. Catalog and query language

Filters: `target_gene`, `region` (e.g. V4), `environment` (e.g. soil),
`geo` (country | bounding box | within N km of a point), `years`,
`platform` (e.g. illumina-miseq), `min_samples_per_study`, `layout`.

Two-stage discovery:

1. **Metadata prefilter** (cheap): candidate studies from ENA/SRA attributes.
2. **QC confirmation**: sample a few reads per candidate run and run the
   checkers to confirm gene/primers/region before inclusion.

`geo_ok` policy makes tolerance explicit, e.g. `geo_ok: metadata|publication`
or strict `metadata`. Nothing is silently dropped: every sample carries
`geo_source` and every study carries a pass/fail reason.

Output: a `SelectionSet` (JSON) that `ampflow run` consumes directly.

## 8. QC checkers (kept from existing code, first-class)

- 16S sequence checker: is this an rRNA 16S read/amplicon?
- Primer checker: IUPAC-aware detection of fwd/rev primers (existing DB).
- Subfragment checker: map primer pair -> V-region.

Output per run: `target_gene`, `primers`, `subfragment` + confidence and
evidence lines. This is the gate before any heavy step and the confirmation
step inside `find`.

## 9. Enrichment (opt-in flags)

- `--with-publications`: paper metadata via PMC/EuropePMC (+ citation DB).
- `--with-environment`: coordinates -> environmental covariates. Sources in scope,
  tiered from the legacy config's 54 API definitions:
  - **Tier 1 (always useful):** SoilGrids (soil properties, incl. pH), OpenMeteo
    (climate), USGS NWIS (water quality), USGS MRDS (mineral deposits), EPA TRI
    (pollution).
  - **Tier 2 (site-specific):** USGS NURE (geochemistry), GeoRoc (rock geochemistry),
    tectonic plates.
- `--geo-from-publication`: text-mined lat/lon from papers, flagged as
  `geo_source: publication`.

All enrichment is non-fatal: missing coverage is recorded, never silent.

## 10. Engines

One interface, several backends; chosen by availability + config:

- `cutadapt` (pip) - primer/quality trimming.
- `vsearch` (external binary) - derep, clustering, tables, mapping.
- `dada2` / `qiime2` (conda, optional) - denoise + taxonomy.

Extras where pip allows (`ampflow[cutadapt]`); external tools are detected at
runtime with actionable errors ("vsearch not found; install X or use --engine
..."). Each engine reports its version into the run manifest.

## 11. Pipeline

Stages: `ingest -> qc -> trim -> denoise -> cluster -> taxonomy -> table ->
report`. Each stage: typed inputs/outputs, a cache key, resume support
(skip-if-complete, no destructive rerun flags), and provenance. `--dry-run`
prints the plan. Every run writes a `RunManifest` + human report.

## 12. Downstream (optional extra `ampflow[downstream]`)

Alpha diversity (observed, Chao1, Shannon, Simpson) + rarefaction; beta
diversity (Bray-Curtis, Jaccard, UniFrac when a tree exists) + PCoA; tidy
TSV/parquet + static plots. Differential abundance deliberately deferred.

## 13. CLI spec (v1)

```
ampflow find "<filter>"            # -> selection.json (+ table)
ampflow run <selection|accession|path> [--source local|ena|sra]
ampflow analyze <table>            # optional extra
ampflow status <run-dir>
ampflow cache [--refresh|--clear]
```

Global: `--root DIR` (state location), `--no-cache`, `--json`, `-v`.

Example:

```
ampflow find --gene 16S --region V4 --env soil --geo USA \
  --years 1990-2023 --platform illumina-miseq --min-samples 10
ampflow find --geo-near 37.87,-122.27 --radius-km 50 --gene 16S
```

## 14. Config and state

Single config object (`ampliconflow.toml` + env overrides + CLI flags).
State root defaults to XDG (`~/.local/share/ampliconflow`) and is fully
configurable, and the scratch directory is user-settable too (`--tmp-dir`,
`AMPLICONFLOW_TMP_DIR`, or the `tmp_dir` field; default `<system temp>/ampliconflow`).
No hardcoded homes or hardcoded `/tmp` anywhere. `ampflow config show` prints the
resolved paths. Layout:

```
<root>/cache/       metadata + query caches
<root>/refs/        primer DB, reference sequences/classifiers
<root>/runs/        per-study run dirs (manifest, artifacts, logs)
<root>/selections/  saved selection sets
```

## 15. Packaging and tooling

`src/` layout, `pyproject.toml` (setuptools), ruff (lint + format), mypy,
pytest, pre-commit, GitHub Actions CI (3.10-3.12). Console script
`ampflow = ampliconflow.cli:main`. Extras: `dev`, `cutadapt`, `downstream`,
`qiime2` (documented conda companion).

## 16. Testing strategy

- Unit: query parsing, geo policy, checkers on tiny fixture reads.
- Integration: one tiny real study (PRJEB2206) end-to-end with mocked network.
- Golden outputs for tables/reports; network calls recorded/replayed.
- Lint + format + type checks gate every change.

## 17. Milestones

- **P0** scaffold: package, CLI shell, CI, tests wired (this commit).
- **P1** local end-to-end + QC labels (no network).
- **P1.4** reference data: the taxonomy reference the P1.5 taxonomy stage assigns
  against (SILVA / GTDB / GSR; a cached classifier under `<root>/refs/`, one canonical
  copy with a TTL). The primer DB is done (`refs/probebase.py`, `ampflow refs update|info`);
  the taxonomy reference is not, and the taxonomy stage cannot run without it.
- **P1.5** sequences to ASV/OTU table: the `engines` interface (runtime detection,
  version into the manifest) with `vsearch` and `dada2`/`qiime2` backends, and the
  pipeline stages `denoise -> cluster -> taxonomy -> table`, writing the count table as
  parquet+zstd and taxonomy assignments as parquet (section 19). Absorbs the legacy
  `build-table` (`docs/triage.md` `cli/commands/build_table.py`, status adapt) and
  salvages the dereplication recipe from the dropped `VsearchAnalyzer` (PROVENANCE.md).
  Closes the gap between P1 (trimmed reads) and P5 (downstream), both of which assume a
  feature table already exists.
- **P1.6** QC completion: the alignment tier of 16S identity (a reference DB behind
  `qc/identity.py`, currently raising), chimera detection (`docs/qc-controls.md` marks it
  unbuilt), and a real control for concatenated mates and odd orientation (synthetic-only
  today). Each lands with the control that exercises it.
- **P1.7** metadata completion: the BioSample adapter, the ENVO and ISO 3166
  controlled vocabularies, the study-level records index, and the `unknown` vs
  `not applicable` encoding (`docs/metadata-plan.md`). Prerequisite for the `find`
  environment and geography filters in P2.
- **P2** `find` over ENA (metadata prefilter + QC confirmation) + cache.
- **P3** SRA source.
- **P4** enrichment: publications, environment, geo-from-publication.
- **P5** downstream diversity (optional extra).
- **P5.5** report + release contract: the study-level `report` stage (section 11;
  the legacy `report` layer is triaged "later") and `ampflow publish` frozen as the
  versioned artifact contract the separate portal consumes (`docs/webapp-plan.md` W0).
- **P6** polish: docs, release, publish to PyPI/GitHub.

## 18. Open questions

1. License: MIT assumed (placeholder) - confirm lab preference.
2. Distribution home: PyPI public, or lab-internal index first?
3. Environment sources: tiered in section 9 (Tier 1 / Tier 2) - confirm the tiering.
4. ~~Do we keep a QIIME 2 dependency at all, or standardise on vsearch + DADA2
   standalone for the denoise path on thar?~~ Resolved 2026-09-10: standardise on
   vsearch; standalone DADA2 stays optional; drop QIIME 2. The ASV table is the default
   (UNOISE3), the OTU table is available at a chosen identity.

## 19. Storage and file formats

Keep everything we store efficient and small (Rue, 2026-09-09).

| data | format | why |
|---|---|---|
| tabular outputs (tables, metadata frames) | parquet with zstd | columnar, small, schema-carrying |
| queryable caches / indexes | sqlite | one file, no server, good for lookups |
| arrays (matrices, embeddings) | npz / npy | compact, no text conversion |
| sequences / trees | gzipped FASTA, compressed Newick | standard, small |
| config, provenance, selection sets | JSON, only when small | human-readable, diffs well |
| logs | compressed + rotated | bounded disk use |

Rules: never pickle (unsafe, version-fragile). Nothing uncompressed above about
1 MB stays on disk in text form. One canonical copy per dataset, no stray
duplicates. Scratch never hardcodes `/tmp`: temporary work goes to the configured
scratch directory (`Config.tmp_path()`), which the user sets via `--tmp-dir`,
`AMPLICONFLOW_TMP_DIR` or the config file. Bundled snapshots are the exception
that may live in git, and only while small (the primer snapshot is 65 KB today;
if we bundle full probeBase with sequences, ship parquet+zstd plus a JSON
provenance sidecar, not pretty JSON). Scratch files are deleted when the task
that created them ends.

### Pipeline-created files

The same rule applies to everything a run writes: artifacts, caches,
intermediates, and logs.

| artifact | format | note |
|---|---|---|
| trimmed / filtered reads | gzipped FASTQ or FASTA | never uncompressed |
| count tables (study, per sample) | parquet + zstd | canonical store; CSV/TSV only on explicit request |
| taxonomy assignments | parquet (optional TSV.gz export) | one row per feature |
| AnnData interop | h5ad, opt-in only | ecosystem standard but the largest format; never the default store |
| derep / cluster intermediates (.uc, uniques) | streamed, summarised to parquet, then deleted | the legacy `.uc` files reached 11 GB on LUCAS; keep summaries only |
| distance matrices / ordinations | npz for arrays, parquet for site scores | no text matrices |
| selection sets / manifests | JSON via `storage.formats.write_json` | auto-gzipped when large |
| logs | compressed, rotated, size-capped | bounded per run |
| reference caches | sqlite or parquet with TTL | one canonical copy |

`--keep-intermediates` retains intermediates; the default deletes them at stage
end. Every run writes a footprint report (`storage.formats.footprint`) so storage
growth is visible. Nothing above roughly 1 MB stays as uncompressed text, no
pickles anywhere, and no dataset is stored twice across run dirs and cache.
