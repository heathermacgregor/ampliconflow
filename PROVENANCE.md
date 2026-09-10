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

## Pending verification (leads from the deep read, not yet confirmed)

| claim | source | status | note |
|---|---|---|---|
| contamination reference path builds `f"{method}_score"` that mismatches created columns -> KeyError | `qc/contamination.py` | pending | my check of L112-124 found `db_score`/`freq_score`/`ubiq_score` created and combined via `endswith("_score")`; the subagent's line refs were off. Confirm at port time. |
| `logger.info` with three positional args and no placeholders | `qc/pipeline.py` | pending | grep for multi-argument logger calls in `qc/` found none. Confirm at port time. |
| `_metadata.py` :: `harmonize_units` divides any distance whose median > 1000 by 100 | `qc/validation/_metadata.py` | pending | flagged as depth-corruption risk; verify before reuse. |
| `infer_region.py` disables temp cleanup and uses unquoted `shell=True` | `infer/infer_region.py` | pending | file-leak and injection surface; verify at port time. |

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
