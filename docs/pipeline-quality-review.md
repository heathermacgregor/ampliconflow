# Pipeline quality review and tickets

Status: draft, 2026-09-14. Author: Clade.
Scope: `ampliconflow` (pipeline + contract). Ordered contract/quality first.

## Verdict

The pipeline is strong as a harmonization and provenance engine, and not yet at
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
