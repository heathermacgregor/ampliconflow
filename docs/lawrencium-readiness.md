# Lawrencium readiness — one test study and the first release

Status: draft assessment, 2026-09-14. Author: Clade.
Question (Rue): what has to change to run the workflow on Lawrencium for 1 small test
study and the first release, at a publication bar (ISME / Nature or similar).

Evidence base: repo `~/ampliconflow` @ `8c48614`; `docs/lawrencium.md`,
`tools/lawrencium-*.sh`, `docs/pipeline-quality-review.md`, `docs/build-vs-adopt.md`,
`docs/engines-plan.md`, `docs/dada2-plan.md`, `CHANGELOG.md`, git state, CI config.

## Status — 2026-09-16

- **B (the software release): done.** `pyproject.toml` is `0.1.0`, the tag
  `v0.1.0` exists, `CITATION.cff` is present, and `origin/main` is in sync.
- **C.1-C.8: done.** The DADA2 engine, the common-reference policy, chimera
  removal, controls/contamination, the depth floor, the unclassified-taxonomy
  report, amplicon-length sanity, quality trimming, the fingerprint gate checks,
  the instrument in the method group and the region-coverage report have all
  shipped. The rows are in `PROVENANCE.md`, and `docs/pipeline-quality-review.md`
  now carries the closed-ticket status.
- **Still open:** C.9 (a MIxS-lite controlled sample vocabulary; the taxonomy TSV
  export now ships as `taxonomy.tsv.gz`), C.10 (the Zenodo DOI), and `PERF-1`
  (the pre-feature stage budget).
- **Cluster-only, needs Lawrencium access:** A.2 compute-node egress, A.3 the
  scheduler values, and the one-study smoke test. A.1 (the stale
  `tools/run_lawrencium.sh`, already gone) and A.4 (DADA2 in
  `tools/lawrencium-setup.sh`, step 5/6) are done.

## Bottom line

The cluster plumbing already exists and is close. The gap is not "make it run on
Slurm" — that path is built (`ampflow batch emit` -> worker.sh -> submit.sh, plus
`lawrencium-run-all.sh`). The gap is three-fold:

1. **Release engineering is not started.** 10 commits are unpushed, there is no tag,
   no version bump, no DOI, no CITATION.
2. **The publication bar is not met by the default engine.** Releases today run
   `--engine vsearch` (UNOISE3). The project's own decision (`docs/build-vs-adopt.md`)
   makes **DADA2 the ASV standard** and says a meta-analysis collection has to clear it.
   DADA2 is implemented but is not installed by the Lawrencium setup.
3. **Quality tickets that a reviewer will name are open:** chimera removal, controls /
   contamination, depth floor, unclassified-taxonomy reporting, one common reference,
   and the slow pre-feature stage (PERF-1).

A small test study can run on Lawrencium now with vsearch. A release you can defend in
ISME/Nature needs items 2 and 3.

## A. To run one small test study on Lawrencium

Already built and correct (tracked): `tools/lawrencium-setup.sh`,
`lawrencium-github-key.sh`, `lawrencium-fix-ssh-config.sh`, `lawrencium-run-batch.sh`,
`lawrencium-run-all.sh`, `docs/lawrencium.md`. Batch path: `ampflow batch emit` writes
`studies.txt`, `worker.sh` (skip-if-released, lock, `run --download`, `enrich
publications`, `publish`, drop the run dir) and `submit.sh`.

Changes:

1. **Delete the stale `tools/run_lawrencium.sh`** (untracked, wrong interface: it calls
   `python3 -m ampliconflow.main --config config/prod.yaml` and a `venv`; neither exists —
   the entry point is the `ampflow` CLI and config is TOML). It is a trap, not a runner.
2. **Test compute-node egress.** The worker downloads FASTQ from ENA. `docs/lawrencium.md`
   flags this as untested. Run one study with `--download`; if egress is blocked, add a
   stage that downloads on a login node / data-transfer node before the array.
3. **Confirm the scheduler values.** `lawrencium-run-all.sh` assumes partition `lr8`,
   account `ac_mak`, qos `lr8_normal`, mem `32G`, concurrency 24. These were being tuned
   from real failures; confirm against the current allocation.
4. **Add DADA2 to the Lawrencium env** (needed for item B.1, see C.1):
   `mamba create -n dada2 -c conda-forge -c bioconda bioconductor-dada2`, and export
   `AMPFLOW_DADA2_RSCRIPT` into the worker (`engines/dada2.py` reads it). The setup
   script installs only vsearch today.
5. **References.** The runner fetches `gsr-v4` (taxonomy) and `silva` (identity). For a
   publication release, replace `gsr-v4` with one common full-length reference (C.2).

One-study smoke test:
```bash
printf 'PRJEB69514\n' > ~/amplicon/smoke.txt
bash tools/lawrencium-run-batch.sh ~/amplicon/smoke.txt
sbatch ~/amplicon/batch/submit.sh
```

## B. The first release (software)

Nothing here exists yet: version is `0.0.1`, `git tag` is empty, `origin/main` is 10
commits behind, `CHANGELOG.md` has only `[Unreleased]`, there is no `CITATION.cff` and no
DOI wiring.

1. Push the 10 local commits (`QG-0`, `EN-1`, `EN-2`, `PV-1`, `IN-1` + docs).
2. Bump `0.0.1` -> `0.1.0`; move `[Unreleased]` to `## [0.1.0] - <date>`.
3. Tag `v0.1.0`, push the tag, confirm CI is green on it (`ci.yml`: ruff, format, pytest
   on 3.10/3.11/3.12).
4. `make build`; archive the sdist/wheel. Connect the repo to **Zenodo**, mint the DOI,
   add it to README and a new `CITATION.cff`.
5. Optional but stated as a product goal: publish to PyPI (`pip install ampliconflow`).

## C. Publication-grade gaps (the ISME/Nature bar)

From `docs/pipeline-quality-review.md`. Done: `QG-0` (release quality gate),
`EN-1` (DADA2), `EN-2` (engine decision), `PV-1` (engine version), `IN-1` (instrument
cross-check). Open, in the order they matter for a paper:

1. **C.1 Engine — DADA2 ASVs.** `docs/build-vs-adopt.md`: DADA2 is the ASV standard; a
   collection for meta-analysis has to clear it. Ship the release from `--engine dada2`.
2. **C.2 `RF-1` One common full-length reference**, hash recorded; a subregion reference
   (GSR) only for a targeted call.
3. **C.3 `QC-1` Chimera removal** (`vsearch --uchime3_denovo` / `--uchime_ref`); rate per
   run and per release, in the gate. No chimera step exists today.
4. **C.4 `QC-2` Controls and contamination.** Detect blanks, label and exclude them,
   report the contamination estimate. Controls exist only in tests today.
5. **C.5 `QC-6` Depth floor** separate from the QC floor; report per-sample depth and the
   excluded-sample list.
6. **C.6 `QC-5` Taxonomy unclassified rate** per rank, in the summary.
7. **C.7 `QC-4` Amplicon-length sanity** vs the inferred region; `QC-3` quality-aware
   trimming; `QC-7` fingerprint checks in the gate; `IN-2` instrument in the method group.
8. **C.8 `RG-1` Region coverage.** 79% of the pilot's runs were region `unknown`; report
   coverage and never aggregate across a known/unknown boundary.
9. **C.9 Data exchange.** BIOM v2.1 + taxonomy TSV export (decided, not built) and a
   MIxS-lite controlled sample vocabulary (to do) — both named as what makes a release
   combinable.
10. **C.10 Provenance.** RO-Crate emit (decided, not built) + a Zenodo DOI per data
    release.

## D. Performance (scaling blocker, fix before the full 869)

`PERF-1`: the Python QC/trim stage dominates. A 2-sample x 2,000-read fixture spent ~10
minutes there; the PRJEB69514 pilot (~14 samples) spent ~10 h in trim/merge. Fine for one
test study with a 24 h task, a real problem for the 869-study list. Budget: ~5,000
reads/s/core. This is a bug, not a feature.

## E. Commands

Local (the clone that holds the 10 commits):
```bash
cd ~/ampliconflow
git push origin main
git tag -a v0.1.0 -m "ampliconflow v0.1.0 - first release"
git push origin v0.1.0
make check && make build
```

Lawrencium login node:
```bash
# one-time
bash tools/lawrencium-setup.sh
# whole list (869 studies) or a smoke test
bash tools/lawrencium-run-all.sh                 # emits; SUBMIT=1 to sbatch
printf 'PRJEB69514\n' > ~/amplicon/smoke.txt
bash tools/lawrencium-run-batch.sh ~/amplicon/smoke.txt
sbatch ~/amplicon/batch/submit.sh
```

Until a tag exists there is no "first release" to pull: `lawrencium-setup.sh` does a
`git pull` of `main`, so it carries the current main either way.
