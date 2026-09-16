# Pipeline quality review and tickets

Status: draft, 2026-09-14. Author: Clade.
Scope: `ampliconflow` (pipeline + contract). Ordered contract/quality first.

## Status — 2026-09-16

Every ticket below is implemented and tested on `main`. The rows are in
`PROVENANCE.md`; key commits are named so a later reader does not re-plan closed
work (a stale reading of this file on 2026-09-16 proposed `QG-0` and `EN-1` as
open when both had shipped).

| Ticket | Status | Where |
|---|---|---|
| QG-0 release quality gate | done | `publish/validate.py::quality_checks`/`quality_gate`; `publish/release.py` writes `manifest.quality` and calls `require_valid_release` (2d51b5d) |
| EN-1 DADA2 ASV backend | done | `engines/dada2.py` (bb012d3, 2724468, f34836d) |
| EN-2 engine decision | done | `docs/build-vs-adopt.md` is the authority; `docs/engines-plan.md` restates it (7adebe6) |
| PV-1 `engine_version` | done | `engines/__init__.py::_parse_version` reads the version from both streams (7adebe6) |
| IN-1 instrument cross-check | done | `qc/instrument.py::verify_instrument` (4501ca7) |
| IN-2 instrument in the method group | done | `qc/cohorts.py::MethodKey.chemistry` (09cbdd8) |
| QC-1 chimera removal | done | `engines/vsearch.py` `uchime*_argv`; `features.py` chimera step; gate rate (09cbdd8) |
| QC-2 controls and contamination | done | `publish/release.py` `_is_control`, `flagged_contaminant`, `summary.controls` |
| QC-3 quality-aware trimming | done | `qc/trim.py::trim_quality_tail`; `--max-ee`/`--min-quality` |
| QC-4 amplicon-length sanity | done | `qc/gate.py` region/length check (47ef8dc) |
| QC-5 taxonomy unclassified rate | done | `publish/release.py` `summary.taxonomy` |
| QC-6 depth floor | done | `--publication-min-reads`; `summary.excluded_samples` (55452ec) |
| QC-7 fingerprint checks in the gate | done | `qc/gate.py` poly-G; `qc/fingerprint.py` (09cbdd8) |
| QC-8 versioned per-run QC contract | done | `pipeline.py::QC_SCHEMA_VERSION` (09cbdd8) |
| RF-1 reference policy | done | `publish/validate.py::comparability_reference`; the reference identity is the FASTA's (a3308c6) |
| RG-1 region coverage | done | `qc/cohorts.py::region_coverage`; the anchored span fills a silent primer call (66e1358) |
| PERF-1 pre-feature speed | open | the primer matcher is cached and thar measured 2.5-3.4x, but the 5,000 reads/s/core budget is not met; profiling remains |

Open beyond these tickets, from `docs/lawrencium-readiness.md`: the C.9 exchange
item still open (a MIxS-lite controlled sample vocabulary; the taxonomy TSV export
now ships as `taxonomy.tsv.gz`) and the C.10 Zenodo DOI. The cluster-only steps (compute-node egress, scheduler
values, the one-study smoke test) need Lawrencium access.

## Verdict (2026-09-14, historical — the status above supersedes this)

The pipeline was strong as a harmonization and provenance engine, and not yet at
the quality bar its own docs set. Two structural problems: the ASV engine is
vsearch UNOISE3 while `docs/build-vs-adopt.md` requires DADA2, and there is no
release-level quality gate. The tickets below close that gap, add instrument
verification and widen QC.

## Tickets

### QG-0 Release-level quality gate (umbrella, do first)
- Why: `publish/validate.py` checks structure (fields, counts, columns, hashes),
  never quality. A consumer cannot trust a release at a glance.
- Change: `validate-release` computes a pass/fail on quality: identity confirmed,
  minimum reads/sample, minimum kept/merged rate, PhiX and adapter under
  threshold, non-empty table, engine and reference recorded. The result is written
  into the manifest as `quality: {passed, checks[]}`.
- Acceptance: a release that fails any check is refused by `write_release`;
  the manifest carries the verdict and the numbers behind it.

### EN-1 DADA2 ASV backend
- Why: `engines/` holds only `vsearch.py`. `--engine dada2` is a CLI choice and a
  version probe, no implementation. `build-vs-adopt.md` calls DADA2 the ASV
  standard and UNOISE3 "defensible but not it".
- Change: implement the ASV denoise/cluster stages against DADA2 in a container
  (its own image, or the QIIME 2 one). Keep vsearch for OTU clustering, `.uc`
  mapping, sintax taxonomy and the alignment identity check. The engine interface
  already exists; add the backend behind it.
- Acceptance: `ampflow run --engine dada2` produces the same table contract on a
  fixture on thar, niced; the manifest records the DADA2 version.

### EN-2 Reconcile the engine decision
- Why: `docs/engines-plan.md` ("confirmed 2026-09-10") says vsearch is the engine
  and DADA2 optional; `docs/build-vs-adopt.md` says DADA2 is required. The code
  follows the older one.
- Change: one decision, stated once, referenced by the other. ASV default = DADA2;
  vsearch = OTU, mapping, taxonomy, identity.
- Acceptance: the two docs agree and name the default engine.

### PV-1 Fix `engine_version`
- Why: the published PRJEB69514 manifest's `engine_version` is the vsearch
  **citation** ("Rognes T, Flouri T, ... (2016)"), not a version. For a product
  whose selling point is provenance, that is a defect.
- Change: capture the version line of `vsearch --version` (not the citation);
  same for every engine. Add a test that `engine_version` matches a version
  pattern and never a citation.
- Acceptance: a published manifest's `engine_version` reads like `2.28.1`.

### IN-1 Instrument verification
- Why: `qc/instrument.py` infers platform/instrument from headers and says
  "a mismatch between metadata and headers is worth flagging", but nothing flags
  it. `qc/fingerprint.py` adds a chemistry hint. Archive metadata is the reliable
  source; header and chemistry inference are cross-checks.
- Change: compare ENA/SRA `instrument_platform` and `instrument_model` against the
  header inference and the chemistry fingerprint, per run. Record the three, their
  agreement, and a confidence. Raise a QC check: platform mismatch = fail, model
  mismatch = warn. Carry the verdict in `qc/<run>.json` and `runs.parquet`.
- Acceptance: a run whose headers contradict its metadata is flagged with both
  values; agreement is recorded when they match.

### IN-2 Instrument in the method group
- Why: instrument chemistry changes the reads, so it belongs in the comparability
  key with region and platform.
- Change: confirm the cohort key includes platform and chemistry; record the
  instrument alongside `method_group` in `runs.parquet`. Do not silently merge runs
  from different chemistries.
- Acceptance: two runs from different platforms or chemistries are never one group.

### QC-1 Chimera detection
- Why: there is no chimera step anywhere (no `uchime` reference in the tree). ASVs
  and OTUs without chimera filtering carry inflated richness.
- Change: `vsearch --uchime3_denovo` for the ASV path, `--uchime_ref` for the OTU
  path against the chosen reference. Report the chimera rate per run and per
  release; add a threshold to the gate.
- Acceptance: a fixture with a known chimera removes it; the rate is in the QC
  report and the release summary.

### QC-2 Controls and contamination
- Why: controls exist only in tests (`tools/make_controls.py`,
  `tests/test_controls.py`); the pipeline does nothing with real blanks.
- Change: detect negative/blank controls (ENA sample attributes and name
  patterns), label them, exclude them from the count table, and report a
  contamination estimate (reads and taxa shared with the controls). Keep the
  controls in the release as evidence.
- Acceptance: a study with a blank control ships it labelled and excluded, with the
  contamination estimate in the summary.

### QC-3 Quality-aware trimming
- Why: trimming is primer/adapter only; there is no expected-error or quality
  truncation, so low-quality tails can enter the features.
- Change: an opt-in expected-error (`maxEE`) or quality truncation step before the
  feature stages, with before/after read counts and quality in the QC report.
- Acceptance: enabling it raises mean merged quality and is recorded.

### QC-4 Amplicon-length sanity
- Why: nothing checks that the merged length fits the inferred region.
- Change: compare the merged-length distribution against the region's expected
  span; flag out-of-range medians or a broad spread (wrong region, bad merge,
  non-target product).
- Acceptance: a run with a wrong amplicon length is flagged with the numbers.

### QC-5 Taxonomy confidence and unclassified rate
- Why: sintax has a cutoff (default 0.80) but the release does not report how much
  went unclassified, so a consumer cannot judge the labels.
- Change: record the cutoff, and report the unclassified/ambiguous fraction per
  rank per release; flag a high rate.
- Acceptance: the summary states the unclassified fraction per rank.

### QC-6 Depth floor for publication
- Why: the gate's `min_reads` is 100, which is a QC floor, not a collection floor.
- Change: parameterize the published floor separately from the QC floor; report
  per-sample depth and the excluded-sample list in the release.
- Acceptance: `min_reads` for publication is a named, tunable value, and the
  release lists any sample below it.

### QC-7 Fingerprint checks in the gate
- Why: `qc/fingerprint.py` observes poly-G, 3' quality drop and quality
  granularity, but only as hints.
- Change: where a fingerprint corroborates or contradicts the declared chemistry,
  raise it as a QC check (warn), consistent with IN-1.
- Acceptance: a NextSeq run with a poly-G signature is reported, not silent.

### QC-8 Versioned per-run QC contract
- Why: `qc/<run>.json` is written but not a named, versioned contract, so
  consumers must guess at fields.
- Change: document the per-run QC schema, version it, and list it in the release
  manifest like the other artifacts.
- Acceptance: a consumer can parse `qc/<run>.json` against a stated schema.

### PERF-1 The pre-feature stage is slow
- Why: the DADA2 acceptance fixture (2 samples x 2,000 reads) spent nearly all of its
  ~10 minutes in the Python QC/trim stage; the DADA2 step itself took ~2-3 minutes. The
  published PRJEB69514 pilot took ~10 h in trim/merge for 14 samples. Same stage as the
  2026-09-13 suite slowdown, which was only partly fixed (the primer index is cached).
- Change: profile the per-read QC/trim path on a fixed 2,000-read fixture (cProfile), find
  the remaining hot loop, set a budget (e.g. 5,000 reads/s/core). A bug, not a feature.
- Acceptance: the 2-sample fixture finishes in well under a minute on one core.

### RF-1 Reference policy
- Why: the pilot published against GSR v4, a subregion reference. Fine for a
  targeted call, but cross-release comparability needs one common reference.
- Change: one common full-length reference (SILVA/GTDB) per release for
  comparability; GSR allowed for a targeted region call. Record both with hashes;
  state which the taxonomy used.
- Acceptance: a release names its comparability reference and its region reference
  separately, each with a hash.

### RG-1 Region inference coverage
- Why: 79% of the pilot's runs are region unknown, so the harmonization key is
  unresolved for most of the study.
- Change: improve inference where evidence exists; keep the honest `unknown` label
  and exclude unknown-region runs from cross-region aggregation.
- Acceptance: a coverage number is reported per release, and aggregation never
  mixes a known region with unknown.

## Order

1. QG-0, PV-1, EN-2 (small, unblock everything, no new dependency).
2. EN-1 (DADA2), QC-1 (chimera): the two biggest quality levers.
3. IN-1, IN-2, QC-7 (instrument): the verification Rue asked for.
4. QC-2, QC-3, QC-4, QC-5, QC-6, QC-8, RF-1, RG-1.
