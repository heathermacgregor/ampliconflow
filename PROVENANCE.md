# Provenance ledger

Every adopted, adapted, rewritten, merged, or dropped element of ampliconflow is
tracked here. Source of truth for the adoption: `workflow_16s` at revision
`de25d93` (2026-07-17). The legacy tree is treated as read-only.

Statuses: **adopted** (kept, same behaviour), **adapted** (same intent, changed
implementation), **rewritten** (idea kept, code new), **merged** (several legacy
implementations collapsed into one), **dropped** (not carried over, reason
given), **new** (no legacy counterpart), **pending** (needs verification).

| ampliconflow | source | status | change | reason |
|---|---|---|---|---|
| `data/primer_snapshot.json` | `primer_db.py` :: `PRIMER_DB` (175 entries) | adopted | extracted to JSON with source metadata, revision, counts, duplicate-name list, sha256 | offline, reproducible, single source of truth for primer data |
| `qc/primer_data.py` :: `Primer` | `primer_db.py` entries (dicts) | adapted | typed model; numeric fields (`tm`, `gc`, `length_nt`, `cov_*`) normalised to `float`/`int`/`None`; `dir`->`direction`, `spec`->`specificity`, `pos`->`position`; raw dict retained as `legacy` | typed access, `-`/blank handling, no silent string maths |
| `qc/primer_data.py` :: `load_snapshot`, `primers`, `by_name`, `get`, `variants` | `primer_db.py` :: `find_primers`, `get_primer` | rewritten | cached loader; name index; duplicates exposed as explicit variants; no regex pre-stored | legacy did a full linear scan twice per call and silently returned the first duplicate name |
| `qc/primer_data.py` :: `_compile`, `IUPAC_TO_REGEX` | `primer_db.py` :: stored `regex` field; `qc/primer_qc.py` :: `_create_iupac_table`; `upstream/sequences/analysis.py` :: `_create_iupac_table` (x2) | merged | one IUPAC table; patterns compiled lazily from `seq` with an LRU cache | five copies of the table and a stored regex that could drift from the sequence |
| `tests/test_primer_data.py` :: snapshot counts | none | new | tests assert 175 entries / 160 unique / 13 duplicate names and revision `de25d93` | pin the snapshot contract |
| `tests/test_primer_data.py` :: IUPAC coverage + match | none | new | every base in every sequence must be covered; 806R realises to a matching concrete sequence | catches uncovered ambiguity codes |
| `refs/probebase.py` :: list fetch + filters + export | `upstream/sequences/primers/probebase.py` :: `download_probebase_csv`, `get_primer_id_from_search`, `process_and_save_primer_data`, `create_and_populate_db` | rewritten | one CSV-export request for the whole list; filter values resolved from the page's own `<select>` options; tenacity retry/backoff; snapshot JSON carries retrieval date, filters and sha256 | legacy scraped the list, then searched, then fetched a detail page per primer, with hardcoded filter strings and no retry or provenance |
| `refs/probebase.py` :: detail fetch | same | adapted | kept for sequences only (the export has none), stdlib `HTMLParser` instead of `bs4`/`lxml`, throttled with a configurable delay | drops two dependencies and avoids 2,970 sequential detail requests unless sequences are actually wanted |
| `cli.py` :: `refs update` / `refs info` | `cli/commands/*` + legacy `main()` in `primers/probebase.py` | adapted | Click group, provenance printout, `--out`/`--limit`/`--with-sequences` options | matches the CLI conventions set by the other verbs |
| `tests/test_probebase.py` + `tests/fixtures/*` | none | new | mocked list, export and detail pages; no network (sockets disabled) | offline, deterministic tests for the fetch layer |

## Pending verification (leads from the deep read, not yet confirmed)

| claim | source | status | note |
|---|---|---|---|
| contamination reference path builds `f"{method}_score"` that mismatches created columns -> KeyError | `qc/contamination.py` | pending | my check of L112-124 found `db_score`/`freq_score`/`ubiq_score` created and combined via `endswith("_score")`; the subagent's line refs were off. Confirm at port time. |
| `logger.info` with three positional args and no placeholders | `qc/pipeline.py` | pending | grep for multi-argument logger calls in `qc/` found none. Confirm at port time. |
| `_metadata.py` :: `harmonize_units` divides any distance whose median > 1000 by 100 | `qc/validation/_metadata.py` | pending | flagged as depth-corruption risk; verify before reuse. |
| `infer_region.py` disables temp cleanup and uses unquoted `shell=True` | `infer/infer_region.py` | pending | file-leak and injection surface; verify at port time. |
| cache TTL default 7 days in code vs 365 days in config | `api/sequence/ena/cache.py`, `config/*` | pending | one policy required; decide at port time. |
| geocoding and ENVO caches have no TTL and default off | `api/sequence/ena/coordinate_fallback.py`, geodesy helpers | pending | stale results and silent no-cache behaviour; verify at port time. |
| `SOILGRIDS_API_URL` contains a stray space (`v 2.0`) | `config/*` (env data constants) | pending | malformed URL; fix when the enrichment layer is adopted. |
| legacy probeBase endpoints (`/lists/probes/`, `/search/results/reference/`, `/results/{id}/`) | `upstream/sequences/primers/probebase.py` L17-19 | resolved 2026-09-09 | live check: the list page and its CSV export work; detail-page shape confirmed on probe 2; the legacy `/search/results/reference/` hop is unnecessary because the export replaces it. Remaining work is the updater's timeout/backoff tuning, not endpoint discovery. |

## Dropped or not carried over

| element | source | status | reason |
|---|---|---|---|
| HTML report generator (writes CSV under an `.html` filename) | `qc/primer_qc.py` :: `_generate_html_report` | dropped | silently mislabels output; reporting belongs to ampliconflow's own report layer |
| HTML report stub | `qc/pipeline.py` :: `_generate_html_report` | dropped | summary-only stub, no real report |
| `VsearchAnalyzer` | `upstream/sequences/analysis.py` | dropped | wrong layer (taxonomy assignment, not QC); broken timeout path (falls through to undefined names); ignored `cache_dir`; filename+size cache key can collide; async+sqlite machinery unused by our runner. Salvage the dereplication recipe into `engines/` later. |
| `seqtk` subprocess dependency | `upstream/sequences/analysis.py` | dropped | undeclared external binary; replace with an internal sampler |
| Biopython in hot loops | `qc/primer_qc.py` (`SeqIO.parse`) | dropped from core | `dnaio` is faster and keeps Biopython out of the dependency set |
| Duplicate V_REGIONS tables | `infer/infer_region.py`, `infer/generate_dataset_report.py`, `infer/infer_region.py.bak_16sgate`, `upstream/sequences/primers/probebase.py`, `utils/amplicon/constants.COMPREHENSIVE_V_REGIONS` | dropped, to be merged | four-plus divergent definitions of the same mapping; consolidate into one table at port time |
| `modules/` subtree (mirror of `downstream/`) | `modules/**` | dropped | near-identical duplicate of `downstream/**`; keep one |
| `finder.py` | `api/sequence/ena/finder.py` | dropped | references `sqlite3` without importing it, uses `self.logger` inside a module-level function, queries a `spatial_index` table and a `cache_manager.clear_expired()` that do not exist. Broken on arrival. |
| Gen-1 `MetadataFetcher` | `api/sequence/ena/sequences.py` | dropped | raises `NameError` (`auto_start_progress`) at construction; superseded by Gen-3 `metadata_fetcher.py` |
| Gen-2 ENA fetch stack | `api/sequence/ena/fetcher.py`, `api/sequence/ena/metadata.py` | dropped | third generation of the same job; keep Gen-3 only |
| duplicate `MetadataManager` | `metadata/manager.py` vs `utils/metadata_utils/manager.py` | dropped (one) | two implementations of the same class; keep one |
| deprecated metadata enrichment module | `metadata/enrichment.py` | dropped | TODO-marked deprecated, logic re-inlined elsewhere |
