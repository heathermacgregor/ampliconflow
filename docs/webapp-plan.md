# Plan: ampliconflow web portal (separate project)

A public, modern, fast, mobile-first site that hosts processed amplicon data from
the pipeline, with easy downloads and online analyses. Comparable in spirit to
MicrobeAtlas and JGI IMG/M, but current in stack and UX. Kept deliberately
**separate from the `ampliconflow` package**: the package produces versioned
artifacts, the portal consumes them through a published contract.

## Scope

In: browse (study, sample, taxonomy, environment, geography), filter and select,
download (parquet / fasta / biom / metadata), light online analyses (alpha and
beta diversity, ordination, group comparison), API access, citation of releases.
Out (initially): uploads, user accounts, heavy job scheduling UI, write APIs.

## Architecture

```
ampliconflow (package)  ->  artifacts (parquet+zstd, manifests, versioned)
        |                             |
        v                             v
  publish step  ------------>  data store (object storage / CDN)
                                      |
                       static site  +  duckdb (file / wasm)  +  small API
                                                              (analyses, jobs)
```

Three options were considered:
- **A. Static-only** with DuckDB-WASM querying parquet over HTTP range requests.
  Cheapest, fastest, infinitely cacheable, works offline (PWA). Limit: no
  server-side compute.
- **B. Server API** (FastAPI + DuckDB/Polars) with a job queue for analyses.
  Flexible, but every read costs a server round trip.
- **C. Hybrid (recommended)**: static-first for browse, filter and download;
  a small API service only for on-demand analyses, with results cached as
  artifacts so repeat requests are static.

## Data contract and storage

- Publish exactly what the package already writes: parquet+zstd tables, small
  JSON manifests, gzipped sequences. Never ship h5ad as the public format.
- Partition by study (and by sample where large); keep a top-level manifest with
  schema version, counts, checksums, licence and citation.
- Small web-side summaries (counts, per-region stats, previews) are precomputed
  so the first page view needs no heavy query.
- DuckDB file (or directory of parquet) as the query surface; DuckDB-WASM in the
  browser reads the same files, so the API and the browser speak one dialect.

## Online analyses

- Catalogue: alpha diversity (observed, Chao1, Shannon, Simpson), rarefaction;
  beta diversity (Bray-Curtis, Jaccard, UniFrac when a tree exists) with PCoA;
  group comparison summaries. Differential abundance stays out of v1.
- Execution: queue (arq or RQ) on thar, niced, writing results as parquet plus a
  Vega-Lite plot spec that the client renders. Results are content-addressed and
  cached, so the same analysis never runs twice.
- Limits: cap input size per request; return a clear "too large, download and run
  locally" path instead of timing out.

## Frontend

- Framework: Astro or SvelteKit with Tailwind; mobile-first, responsive, no
  client-side page bloat; PWA for offline browse.
- Charts: Vega-Lite or Observable Plot (declarative, small, mobile-friendly).
- Maps: MapLibre GL (open, fast, touch-friendly) for sample geography.
- Tables: virtualised (TanStack Table) so thousands of rows scroll smoothly.
- Search: Pagefind for content; DuckDB queries for data filters.

## Downloads

- Selection-based downloads with size previews and format choice
  (parquet / fasta / biom / metadata TSV.gz).
- Stable URLs per release; Zenodo DOI per data release for citable snapshots.

## Hosting and operations

- Static assets + data on object storage behind a CDN. MinIO is already in the
  local environment; a small VM or container runs the analysis API.
- Separate repository (`ampliconflow-web`) with its own CI; it depends only on the
  published artifact contract, never on the package internals.
- Versioned data releases so the site can state exactly which pipeline version
  produced what is shown.

## Existing projects checked (preflight)

- **MGnify (EBI)** is the closest modern equivalent: amplicon portal plus API plus
  downloads. Worth copying patterns (study pages, API shape, download bundles).
- **MicrobeAtlas**: the visual-analytics model to emulate; simpler backend.
- **Qiita**, **MG-RAST**, **JGI IMG/M**: capable but heavyweight and dated in UX;
  adopting one would mean inheriting their stack rather than our artifacts.
- Conclusion: build a thin portal over our own artifacts, borrowing MGnify's
  shapes and MicrobeAtlas's visual model, rather than adopting a platform.

## Skills and tools that fit

- Skill: `building-python-web-apps` (web-app architecture) for the API service.
- Skills already present for docs and diagrams: `diagram-maker`,
  `markdown-mermaid-writing` (available on ClawHub), `doc-index`, `wiki-maintainer`.
- Libraries: FastAPI or Litestar, DuckDB (+ duckdb-wasm), Polars for server-side
  prep, Astro or SvelteKit, Tailwind, MapLibre GL, Vega-Lite, Pagefind, arq/RQ for
  the queue.
- Infrastructure: MinIO/S3-compatible storage, CDN, GitHub Actions for the web repo.

## Milestones

- W0: artifact contract frozen; static skeleton with one study page and a download.
- W1: browse and filter (taxonomy, environment, geography, dates) + search.
- W2: maps and study/sample pages, mobile polish.
- W3: online analyses (API + queue + cached results).
- W4: API docs, release/DOI workflow, PWA offline mode.

## Open questions

1. Scale: how many studies/samples are expected in the first public release, and
   how fast does that grow? It decides static-only versus hybrid.
2. Hosting: KBase/MinIO, lab server, or commercial cloud? Affects CDN and cost.
3. Analyses: is the v1 catalogue above enough, or is differential abundance
   expected early?
4. Who maintains the site, and does it need institutional branding and a licence
   page (data licence separate from code)?
