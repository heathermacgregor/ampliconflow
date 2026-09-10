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
| `qc/primers.py` :: `scan_read`, `match`, `PatternIndex`, `check_fastq` | `qc/primer_qc.py` :: `PrimerQC.check_primers_regex`, `check_primers_cutadapt`; `upstream/sequences/analysis.py` :: `PrimerChecker._analyze_file` | adapted | pure-Python bounded-mismatch matcher with a block-anchor prefilter; one reverse complement per read instead of per read per primer; dnaio instead of Biopython in the loop; explicit `window`/`max_mismatches`/`max_reads` knobs | the legacy path spawned one cutadapt subprocess per primer and recomputed the reverse complement inside the per-primer loop; cutadapt stderr wording varies by version |
| `qc/primers.py` :: `ADAPTERS`, `PHIX_SEQUENCE`, `_contamination_frequencies` | `qc/primer_qc.py` :: `ILLUMINA_ADAPTERS`, `PHIX_SEQUENCE`, `check_contamination` | adapted | same constants; both strands searched instead of the read only | reverse-complement adapters were missed by a forward-only substring test |
| `qc/primers.py` :: per-primer rate | `qc/primer_qc.py` :: `check_primers_regex` | adapted | counts reads per primer, keeping the best mismatch count per read, so every rate stays within 0 to 1 | legacy counted hits, so a primer detected at both ends of a read could report a rate above 100% |
| `qc/gene.py` :: `check_16s`, `check_fastq`, `verdict` | `upstream/sequences/analysis.py` :: `Validate16S` | adapted | primer evidence plus a length floor, a capped per-file pass rate, and a run-level `QcVerdict` carrying evidence lines | the legacy alignment path needs a vsearch 16S UDB; the verdict must state what was actually checked, not an alignment identity we did not compute |
| `qc/subfragment.py` :: `V_REGIONS`, `EXPECTED_AMPLICON`, `identify_subfragment`, `primer_position` | `infer/infer_region.py` :: `V_REGIONS`, `PRIMERS`, `EXPECTED_AMP`; `upstream/sequences/analysis.py` :: `PrimerFinder.infer_region_from_primer_pairs` | merged | one region table; coordinates resolve from our snapshot first with a documented fallback table; interval containment replaces the pair-index lookup; consecutive regions collapse to the conventional label (V3-V4) | four divergent copies of the table; the legacy lookup needed a prebuilt pair map |
| `qc/__init__.py` :: export surface | `qc/__init__.py` | adapted | explicit `__all__`, aliased file-level entry points (`check_primers`, `check_16s_reads`), no eager pandas/anndata/plotly import | the legacy package import pulled the whole stack and slowed CLI start |
| `cli.py` :: `qc` | none | new | `ampflow qc <fastq...>` with `--max-reads/--window/--mismatches/--min-rate/--json` | the checkers were library-only in the legacy tree |
| `tests/test_primers.py`, `tests/test_gene.py`, `tests/test_subfragment.py` | none | new | synthetic FASTQ (plain and gzip): orientation, IUPAC tolerance, mismatch budget, window ends, read cap, contamination, region mapping, verdict evidence | pin the ported behaviour offline |
| `qc/primers.py` :: anchored detection, `error_rate`, alias collapse, `primer_state` | `qc/primer_qc.py` :: `check_primers_regex` (5'/3' windows); `cutadapt --error-rate` semantics | adapted | a site must sit within `anchor_tolerance` bases of a read end to count as detected; the mismatch budget scales with primer length; primers sharing a sequence collapse to one entry with variants; anchored, exact and internal rates are reported separately | measured on 500 real reads: with no anchor rule, 1492R and GM4R "detected" 23.6% of a V4-style library at offsets 9 to 11, and eight aliases of one conserved site each reported about 14%. Those reads are primer-trimmed, so internal matches are conserved-region hits, not primer sites |
| `qc/primers.py` :: anchor-driven verification | `qc/primer_qc.py` :: `check_primers_cutadapt` | adapted | exact anchor blocks seed and drive verification, so only plausible start offsets are scored | 13.1 ms/read before, 5.1 ms/read after, same 500-read slice |
| `qc/gene.py` :: length-versus-region check, `MERGED_MIN_LENGTH` | `infer/infer_region.py` :: `is_merged_read` (320 bp threshold), `EXPECTED_AMP`; `qc/primer_qc.py` :: `validate_trimming` intent | adapted | observed mean read length is compared with the expected amplicon range for the inferred region, and a likely-merged flag comes from the adopted 320 bp threshold | catches a wrong region claim and unimplemented merging before downstream steps run |

## Pending verification (leads from the deep read, not yet confirmed)

| claim | source | status | note |
|---|---|---|---|
| contamination reference path builds `f"{method}_score"` that mismatches created columns -> KeyError | `qc/contamination.py` | pending | my check of L112-124 found `db_score`/`freq_score`/`ubiq_score` created and combined via `endswith("_score")`; the subagent's line refs were off. Confirm at port time. |
| `logger.info` with three positional args and no placeholders | `qc/pipeline.py` | pending | grep for multi-argument logger calls in `qc/` found none. Confirm at port time. |
| `_metadata.py` :: `harmonize_units` divides any distance whose median > 1000 by 100 | `qc/validation/_metadata.py` | pending | flagged as depth-corruption risk; verify before reuse. |
| `infer_region.py` disables temp cleanup and uses unquoted `shell=True` | `infer/infer_region.py` | resolved 2026-09-09 | only the region and primer coordinate tables were adopted; the temp-file and shell code path is not carried over, so the leak and injection surface are avoided. |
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
| `cutadapt` subprocess path (one process per primer) | `qc/primer_qc.py` :: `check_primers_cutadapt` | dropped from core | up to one subprocess per primer per file, plus version-brittle stderr parsing; the in-process matcher reports the same signal. A cutadapt engine can wrap `qc/primers.py` later without an API change. |
| pandas frame and CSV report | `qc/primer_qc.py` :: `batch_check` | dropped | reporting belongs to our own report layer; pandas stays out of the QC path |
