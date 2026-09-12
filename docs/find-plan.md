# Plan: finding samples (`ampflow find`)

Goal: a single query that returns a reproducible **selection set** of studies and
samples matching biological, spatial and temporal filters, with repository claims
confirmed by our own checkers where it matters.

Example target:

```
ampflow find --gene 16S --region V4 --env soil --geo USA \
  --years 1990-2023 --platform illumina-miseq --min-samples 10
ampflow find --geo-near 37.87,-122.27 --radius-km 50 --gene 16S
```

## Stages

1. **Query spec** (in `catalog/query.py`): target gene, region, environment,
   geo (place | near + radius), year range, platform, minimum samples per study,
   `geo_ok` policy. Serialisable to JSON so a query can be saved and re-run.
2. **Metadata prefilter** (cheap, repository-side):
   - ENA portal API first (`search`, `filereport`, `searchFields`) because it
     also mirrors many SRA runs. NCBI eutils (`esearch`, `esummary`) covers gaps.
   - Fields per sample: sample/study/run accessions, lat/lon, collection date,
     environment terms, instrument model, library strategy/source, target gene
     where the submitter provided it.
   - Pagination with `limit`/`offset`, tenacity retry/backoff, polite user agent
     carrying a contact address.
3. **Filtering**:
   - environment: expand a term (e.g. "soil") through OLS/ENVO, then match against
     submitted environment fields and free text; record match provenance.
   - geography: `place` -> country/bbox via `pycountry` (+ Nominatim for cities);
     `--geo-near` -> haversine radius. Each sample carries
     `geo_source: metadata | publication | none`, and `geo_ok` decides what is
     acceptable (nothing is silently dropped).
   - years: parsed from collection dates, including partial dates (`2016-07`).
   - platform: instrument-model mapping (`illumina-miseq` -> "Illumina MiSeq").
   - `min-samples-per-study`: group by study, count, keep or report.
4. **QC confirmation** (optional, staged): for candidates whose labels are missing
   or ambiguous, stream the first N reads of a run from ENA and run the checkers
   (16S, primer, subfragment). Cache verdicts per run + checker version.
   Default `--confirm auto` (confirm only unlabelled/ambiguous claims);
   `--confirm none` for speed; `--confirm all` for a clean curated set.
5. **Selection set**: JSON (auto-gzipped when large) with the query, filters,
   provenance (endpoints, timestamps, counts) and per-item include/exclude
   reasons; plus a parquet table for review. `ampflow find --explain` prints why
   items were excluded.

## Reuse from the legacy tree

Consolidate the three ENA generations into one source module. Candidates from the
deep read: `ena/metadata_fetcher.py` (Gen-3), `ena/sample_parser.py`,
`ena/coordinate_extractor.py`, `ena/coordinate_fallback.py`, `ena/cache.py`,
`ena/quality_metrics.py`, `metadata/manager.py`. Drop `finder.py` (broken) and the
Gen-1/Gen-2 fetchers (see PROVENANCE.md).

## To build

- `catalog/query.py::parse` (string/CLI -> Query) and validation with helpful errors.
- Geo resolution (`pycountry` today; add `geopy` + `shapely` when this stage starts).
- ENVO/OLS term expansion with caching.
- Selection-set writer via `storage.formats` (small JSON, parquet side table).
- QC confirmation wiring (streaming partial reads -> checkers, verdict cache).
- CLI wiring for `find` (currently a stub) plus `--explain`, `--limit`, `--out`.
- Tests with respx fixtures for ENA responses; unit tests for geo math, date
  parsing, term expansion, and the min-samples grouping. No network in tests.

## Open decisions

1. Term expansion depth: exact ENVO descendants only, or also free-text matching
   with a confidence score?
2. QC confirmation default: `auto` (proposed) vs `none` for the first cut.
3. Gazetteer: `pycountry` + Nominatim only, or bundle a small country/bbox table
   offline so `--geo USA` works without network?
4. Cached metadata store: sqlite now, duckdb later for large corpora (adds a
   dependency; defer until the cache is actually big).

## Status (2026-09-11)

Implemented (MVP): `Query` + `parse` (a short filter string such as
`gene=16S region=V4 min_samples=2`), `ENASource.search` (one capped ENA `read_run` scan;
base `library_strategy="AMPLICON"`, the gene pushed as a `target_gene` wildcard, then
client-side gene/region/environment/platform/year filters), the `find` CLI with text or
`--json` output, and a `SelectionSet` result.

Verified live on thar: `find --gene 16S --limit 2000` returned 90 studies / 1,980 samples;
`find 'gene=16S region=V4 min_samples=2' --limit 2000` returned 5 (a soil V4-V5 study, a
loggerhead-turtle 16S V3-V4 study, planktonic V4/V5, and so on).

Geography works: `--geo` is a `country` wildcard pushed to ENA, and `--geo-near` plus
`--radius-km` bring the coordinates back and measure with the haversine formula (the
`read_run` report does carry `country`, `lat`/`lon` and a DMS `location`; see
`docs/discovery-at-scale.md`). `--all` walks the whole archive by `first_public` slices,
because the Portal API has no paging and `limit=0` truncates.

Not built yet: ENVO/OLS term expansion, an NCBI eutils fallback, `--explain`, writing the
selection set to `<out>`, and the optional QC confirmation stage. A default search is still
a capped window (`--limit`); use `--all` for the archive.
