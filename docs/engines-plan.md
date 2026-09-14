# Plan: engines and the ASV/OTU table (P1.5)

Goal: turn trimmed reads into a feature table (ASV or OTU) with taxonomy, through one
engine interface, so `ampflow run` produces the product the package exists for. Today the
pipeline stops at trimmed reads (`discover -> qc -> trim -> manifest`); the stages
`denoise -> cluster -> taxonomy -> table` are stubs (`engines/__init__.py` returns False
for every engine and `require()` always raises).

## Stages

`denoise -> cluster -> taxonomy -> table`, each a pipeline stage with a cache key, resume
support, and its tool version recorded in the manifest.

- **denoise** - reads to unique sequences (and, for the ASV path, to ZOTUs).
- **cluster** - uniques to features (OTUs by identity, or ASVs by UNOISE3).
- **taxonomy** - features against a reference (sintax).
- **table** - a features x samples count table, plus the taxonomy assignments.

## Engine interface

One interface, several backends, chosen by availability and config:

- `detect()` - which engines are installed (binary on PATH or importable) and their
  versions. The stub already names the set: `vsearch`, `dada2`, `cutadapt`.
- `require(name)` - raise `EngineNotAvailable` with an actionable message
  ("vsearch not found; install it or pass --engine ..."), never a bare failure.
- `run(...)` - typed input to typed output. Every call records the engine name and version
  into the run manifest (`pipeline._tool_versions` already collects versions).

Rules: `core` never imports an engine; engines are optional at runtime; a run states which
engine and version produced each artifact.

## Backends

### vsearch (first, and the recommendation for the whole path)

`vsearch` alone covers every stage, which is why the legacy pipeline leaned on it:

- `--derep_fulllength` - dereplicate to uniques.
- `--cluster_unoise` - UNOISE3, the **ASV** path (ZOTUs, no DADA2 needed).
- `--cluster_size` / `--cluster_fast` at an identity - the **OTU** path.
- `--usearch_global` (`.uc`) - map reads to features, the counts behind the table.
- `--sintax` - taxonomy against a reference.

It is a single binary, already run on thar, and its outputs (uniques, `.uc`, centroids)
are the inputs the legacy `build-table` consumed.

### dada2 / qiime2 (second, optional)

- `dada2` denoise + `assignTaxonomy` is the alternative ASV path, wrapped by QIIME 2.
- Heavy and conda-bound; thar only. Kept as an optional backend, not the default.
- **Recommendation (DESIGN section 18 q4):** standardise on vsearch + standalone DADA2 and
  drop QIIME 2. vsearch alone is enough to ship P1.5; DADA2 stays an optional extra.

### cutadapt

- Optional trimming engine. The in-process trim (`qc/trim.py`) stays the default, so a
  cutadapt backend can wrap it later without an API change (PROVENANCE.md).

## Reference data (P1.4)

- The taxonomy stage needs a reference; the primer DB is done (`refs/probebase.py`,
  `ampflow refs update|info`).
- The taxonomy reference (SILVA / GTDB / GSR) is cached under `<root>/refs/` as one
  canonical copy. Built in P1.4 as `refs/taxonomy.py`: `ampflow refs taxonomy
  list|status|fetch` (GSR-DB V4, V3-V4, full), `run --taxonomy-ref` takes a name or a
  path, and every table records the reference sha256 and size. SILVA 138.2 and GTDB
  bacterial SSU are registered too, and `fetch` can build a vsearch UDB (`--no-udb`
  skips it).
- The reference identity and version are recorded with every table, because an assignment
  is only meaningful against a named reference.

## Table contract (DESIGN section 19)

- **Count table:** parquet + zstd, one row per feature (id, representative sequence,
  taxonomy), one column per sample (or one row per feature x sample, long form, if it
  stays smaller). CSV/TSV only on explicit request.
- **Taxonomy assignments:** parquet, one row per feature.
- **Intermediates** (uniques, `.uc`): streamed, summarised to parquet, then deleted at
  stage end unless `--keep-intermediates`. The legacy `.uc` files reached 11 GB on LUCAS,
  what is kept is the summary only.
- Every run writes a footprint report (`storage.formats.footprint`).

## Reuse from the legacy tree

- **Adopt:** `cli/commands/build_table.py` (`docs/triage.md`, status `adapt`) - the
  OTU/ASV table builder with multi-method support and provenance tracking.
- **Salvage:** the dereplication recipe from the dropped `VsearchAnalyzer`
  (`upstream/sequences/analysis.py`, PROVENANCE.md) into `engines/`.
- **Drop:** the rest of the legacy engine/viz code (triage: `later`).

## Wiring

- `run_pipeline` gains the four stages, each skipped when its artifacts exist, so a rerun
  resumes.
- CLI: `--engine vsearch|dada2`, `--taxonomy-ref PATH`, `--min-feature-size N`,
  `--keep-intermediates`.
- The manifest records engine, version, reference and parameters per stage.

## To build

1. [x] The `engines` interface (detect, version, run) plus a backend registry.
2. [x] The vsearch backend: derep, UNOISE3 (ASV) and cluster (OTU), `.uc` mapping, sintax.
3. [x] The taxonomy stage against the P1.4 reference (`features.run_feature_stages`).
4. [x] The table writer (parquet + zstd) and the footprint report.
5. [x] Tests: mock the process runner and assert the stage wiring and the table shape.

Status 2026-09-11: the four stages are wired into `run_pipeline` (opt-in via `--engine`),
the table writer and footprint land in `table.py` / `pipeline.py`, and the CLI carries
`--engine`, `--taxonomy-ref`, `--table-mode`, `--cluster-identity`, `--min-feature-size`,
`--threads` and `--keep-intermediates`. The one real vsearch control on thar is still
outstanding - it needs P1.4's taxonomy reference and a real run, not the CI mock.

## Testing and hosts

- **CI:** no vsearch or dada2 installed. Mock the process runner, assert the pipeline
  stages run and the table contract holds, with golden small outputs.
- **thar:** real vsearch runs, `nice -n 10`, threads capped; one real control end to end
  on an existing fixture, writing into the configured tmp dir and deleted afterwards.
- **niya:** never; this is heavy compute (HOST POLICY).

## Decisions

Superseded 2026-09-14 by `docs/build-vs-adopt.md` ("Quality first"), which is the
authority on the engine. Restated here so the two docs agree.

1. ASV denoising is **DADA2**, run from a container. vsearch keeps the steps it is
   good at: the OTU path (identity clustering), `.uc` mapping, sintax taxonomy and
   the alignment identity check.
2. Taxonomy reference: chosen per run and recorded with the table (SILVA / GTDB / GSR);
   the version is pinned in the run manifest.
3. QIIME 2 is dropped. DADA2 is not optional when the run claims `--mode asv`.
