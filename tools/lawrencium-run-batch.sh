#!/bin/bash
# Emit an ampliconflow batch for Lawrencium and say how to submit it.
#
#   bash lawrencium-run-batch.sh [studies.txt]
#
# With no argument it writes a small starter list (a real, ENA-hosted smoke test) into
# ~/amplicon/studies.txt. Put one accession per line to give it your own list.
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
# The batch directory (submit.sh, logs, locks); see lawrencium-go.sh for why it defaults to
# the repo rather than to scratch.
BATCH_DIR="${BATCH_DIR:-$WORK/batch}"
REPO="$WORK/ampliconflow"
STUDIES="${1:-$WORK/studies.txt}"

echo "== environment =="
if ! command -v conda >/dev/null 2>&1; then
  for prefix in "$HOME/miniconda3" "$HOME/miniconda" "$HOME/anaconda3" /opt/conda; do
    if [ -f "$prefix/etc/profile.d/conda.sh" ]; then
      # shellcheck disable=SC1091
      source "$prefix/etc/profile.d/conda.sh"
      break
    fi
  done
fi
command -v conda >/dev/null 2>&1 || {
  echo "conda not found; run lawrencium-setup.sh first" >&2
  exit 1
}
CONDA_BASE="$(conda info --base)"
# shellcheck disable=SC1091
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate ampliconflow
ampflow --version
echo "conda base: $CONDA_BASE"

echo "== studies =="
if [ ! -f "$STUDIES" ]; then
  cat > "$STUDIES" <<'LIST'
# one accession per line; blank lines and # comments are ignored.
# These three are real ENA 16S amplicon studies and are the smoke test.
PRJEB69514
PRJNA851447
PRJEB2206
LIST
fi
echo "list: $STUDIES ($(grep -cvE '^[[:space:]]*(#|$)' "$STUDIES") accession(s))"

echo "== emit =="
# Engine: vsearch by default; ENGINE=dada2 for a publication-grade ASV run, which needs a
# dada2 Rscript. Auto-detect one under the active conda base unless DADA2_RSCRIPT is set.
DADA2_ENV="${DADA2_ENV:-dada2}"
DADA2_RSCRIPT="${DADA2_RSCRIPT:-$CONDA_BASE/envs/$DADA2_ENV/bin/Rscript}"
[ -x "$DADA2_RSCRIPT" ] || DADA2_RSCRIPT=""

emit() {
  local dada2=() shared=()
  [ -n "$DADA2_RSCRIPT" ] && dada2=(--dada2-rscript "$DADA2_RSCRIPT")
  # Two arrays can share one lock dir and one log dir (small studies and long studies), so
  # the reset, status and projects tools keep reading a single place.
  [ -n "${LOCK_DIR:-}" ] && shared+=(--locks "$LOCK_DIR")
  [ -n "${LOG_DIR:-}" ] && shared+=(--logs "$LOG_DIR")
  [ -n "${JOB_NAME:-}" ] && shared+=(--job-name "$JOB_NAME")
  [ -n "${ENRICH_TIMEOUT:-}" ] && shared+=(--enrich-timeout "$ENRICH_TIMEOUT")
  ampflow batch emit "$STUDIES" \
    --out "$BATCH_DIR" \
    --runs-root "${RUNS_ROOT:-$WORK/runs}" \
    --releases-root "${RELEASES_ROOT:-$WORK/releases}" \
    --activate "$CONDA_BASE" \
    --engine "${ENGINE:-vsearch}" \
    "${dada2[@]+"${dada2[@]}"}" \
    --threads "${THREADS:-4}" --jobs "${JOBS:-4}" \
    --time "${WALLTIME:-24:00:00}" \
    "${shared[@]+"${shared[@]}"}" \
    "$@"
}
# PARTITION, ACCOUNT and QOS are site-specific. Some clusters reject a job with
# "Invalid partition name" (no partition) or "Invalid qos specification" (no qos).
args=()
[ -n "${PARTITION:-}" ] && args+=(--partition "$PARTITION")
[ -n "${ACCOUNT:-}" ] && args+=(--account "$ACCOUNT")
[ -n "${QOS:-}" ] && args+=(--qos "$QOS")
[ -n "${MEM:-}" ] && args+=(--mem "$MEM")
[ -n "${TAXONOMY_REF:-}" ] && args+=(--taxonomy-ref "$TAXONOMY_REF")
# A full-length reference for the identity check goes through the run flags; the taxonomy
# reference stays independent (detection full-length, assignment subregion).
[ -n "${CONCURRENCY:-}" ] && args+=(--concurrency "$CONCURRENCY")
# READ_FILTER=1 (the default in lawrencium-go.sh) keeps only the reads that align to the
# identity reference, which drops the ITS/18S/COI reads a multilocus run can carry into a
# 16S table. It aligns every read, so it is the most expensive step in the pipeline.
if [ -n "${IDENTITY_REF:-}" ]; then
  run_flags="--identity-ref $IDENTITY_REF"
  [ "${READ_FILTER:-0}" = "1" ] && run_flags="$run_flags --read-filter"
  args+=(--run-flags "$run_flags")
fi
# Publication-grade publish: PUBLISH_FLAGS="--publication" turns on the strict gate.
[ -n "${PUBLISH_FLAGS:-}" ] && args+=(--publish-flags "$PUBLISH_FLAGS")
emit "${args[@]+"${args[@]}"}"
echo "engine: ${ENGINE:-vsearch}  dada2 Rscript: ${DADA2_RSCRIPT:-<none>}"
echo "concurrency: ${CONCURRENCY:-<24>}  jname: ${JOB_NAME:-<ampflow-batch>}"
echo "locks/logs: ${LOCK_DIR:-<out>/locks} / ${LOG_DIR:-<out>/logs}  enrich timeout: ${ENRICH_TIMEOUT:-<default>}s"
echo "runs: ${RUNS_ROOT:-$WORK/runs}"
echo "releases: ${RELEASES_ROOT:-$WORK/releases}"
echo "publish: ${PUBLISH_FLAGS:-<default lenient gate>}"
echo "partition: ${PARTITION:-<slurm default>}  account: ${ACCOUNT:-<none>}  qos: ${QOS:-<none>}  mem: ${MEM:-<cluster default>}  taxonomy: ${TAXONOMY_REF:-<none>}  identity: ${IDENTITY_REF:-<none>}  time: ${WALLTIME:-24:00:00}"

echo
echo "review $WORK/batch/submit.sh (partition, time), then submit:"
echo "  sbatch $WORK/batch/submit.sh"
echo
echo "for a one-study smoke test first:"
echo "  printf 'PRJEB69514\\n' > $WORK/smoke.txt"
echo "  bash $0 $WORK/smoke.txt"
