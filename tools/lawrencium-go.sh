#!/bin/bash
# One command to run the release batch on Lawrencium:
#   bash tools/lawrencium-go.sh
#
# It does what a person would otherwise type by hand: finds a filesystem with room,
# keeps runs/state/references OFF the quota'd $HOME, fetches the two taxonomy
# references the worker needs, emits the batch and submits it. Safe to re-run: a
# study that already has a release is skipped, and the references are reused.
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
REPO_DIR="${REPO_DIR:-$WORK/ampliconflow}"
ENV_NAME="${ENV_NAME:-ampliconflow}"
LIST="${LIST:-$WORK/release_01.txt}"
SMOKE="${SMOKE:-0}"
PARTITION="${PARTITION:-lr8}"
ACCOUNT="${ACCOUNT:-ac_mak}"
QOS="${QOS:-lr8_normal}"
MEM="${MEM:-32G}"
THREADS="${THREADS:-4}"
JOBS="${JOBS:-4}"
WALLTIME="${WALLTIME:-24:00:00}"
CONCURRENCY="${CONCURRENCY:-24}"
ENGINE="${ENGINE:-vsearch}"
PUBLISH_FLAGS="${PUBLISH_FLAGS:-}"
REFS="${REFS:-silva gsr-full}"

# ---- conda + env -----------------------------------------------------------
command -v conda >/dev/null 2>&1 || {
  for p in "$HOME/miniconda3" "$HOME/miniconda" "$HOME/anaconda3" /opt/conda; do
    [ -f "$p/etc/profile.d/conda.sh" ] && . "$p/etc/profile.d/conda.sh" && break
  done
}
command -v conda >/dev/null 2>&1 || {
  echo "ERROR: conda not found. module load conda, then run this again." >&2; exit 1; }
CONDA_BASE="$(conda info --base)"
. "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$ENV_NAME" 2>/dev/null || {
  echo "ERROR: no conda env '$ENV_NAME'. Run: bash $REPO_DIR/tools/lawrencium-setup.sh" >&2
  exit 1; }
command -v ampflow >/dev/null 2>&1 || {
  echo "ERROR: ampflow missing from '$ENV_NAME'. Run tools/lawrencium-setup.sh" >&2; exit 1; }

# ---- a filesystem with room, never $HOME -----------------------------------
pick_base() {
  for candidate in "${SCRATCH:-}" /global/scratch/users/"$USER" /global/scratch2/users/"$USER" \
                   /global/scratch/"$USER" /scratch/"$USER"; do
    [ -n "$candidate" ] && [ -d "$candidate" ] && [ -w "$candidate" ] && { echo "$candidate"; return; }
  done
}
BASE="$(pick_base || true)"
if [ -z "$BASE" ]; then
  echo "ERROR: no writable scratch found. Send Clade the output of: df -h" >&2
  exit 1
fi
STATE="${STATE:-$BASE/ampliconflow-state}"
RUNS_ROOT="${RUNS_ROOT:-$BASE/ampliconflow-runs}"
RELEASES_ROOT="${RELEASES_ROOT:-$BASE/ampliconflow-releases}"
export AMPLICONFLOW_ROOT="$STATE"
mkdir -p "$WORK" "$STATE" "$RUNS_ROOT" "$RELEASES_ROOT"
echo "== space =="
df -h "$BASE" | tail -1
echo "base=$BASE"
echo "state=$STATE"
echo "runs=$RUNS_ROOT"
echo "releases=$RELEASES_ROOT"

# ---- code ------------------------------------------------------------------
[ -d "$REPO_DIR/.git" ] || { echo "ERROR: no repo at $REPO_DIR" >&2; exit 1; }
cd "$REPO_DIR"
git pull --ff-only
git log --oneline -1

# ---- references (the worker cannot run without them) -----------------------
# One reference at a time, on this login node. `srun` here is a trap: it rejects the
# batch qos ("Invalid qos specification") and takes the whole run down with it.
fetch_ref() {
  local name="$1"
  echo "== ref $name =="
  nice -n 19 ampflow refs taxonomy fetch "$name" || echo "WARNING: ref $name failed" >&2
}
for ref in $REFS; do fetch_ref "$ref"; done
ampflow refs taxonomy status || true

# Taxonomy needs labels, so it takes SILVA (full-length, positional ranks): one common
# full-length reference for the whole release.
TAXONOMY_REF="$(ls "$STATE"/refs/silva-138.2.sintax.udb "$STATE"/refs/silva-138.2.sintax.fasta 2>/dev/null | head -1 || true)"
# Identity only asks whether a read is 16S, so it takes the GSR full-length sequences
# (90,231 of them, no labels needed) because they are far smaller than SILVA, and 24 tasks
# align at once. SILVA is the fallback.
IDENTITY_REF="$(ls "$STATE"/refs/gsr-full.udb "$STATE"/refs/gsr-full.fasta 2>/dev/null | head -1 || true)"
if [ -z "$IDENTITY_REF" ]; then
  IDENTITY_REF="$(ls "$STATE"/refs/silva-138.2.sintax.udb "$STATE"/refs/silva-138.2.sintax.fasta 2>/dev/null | head -1 || true)"
fi
echo "taxonomy ref: ${TAXONOMY_REF:-<missing>}"
echo "identity ref: ${IDENTITY_REF:-<missing>}"

# Never submit a batch the worker cannot run: a missing reference fails 772 tasks in a row.
if [ -z "$TAXONOMY_REF" ] || [ -z "$IDENTITY_REF" ]; then
  echo "ERROR: a reference is missing, so the batch was NOT submitted." >&2
  echo "  taxonomy: ${TAXONOMY_REF:-<missing>}" >&2
  echo "  identity: ${IDENTITY_REF:-<missing>}" >&2
  echo "  refs dir: $STATE/refs" >&2
  exit 1
fi

# ---- list ------------------------------------------------------------------
if [ "$SMOKE" = "1" ]; then printf 'PRJEB69514\n' > "$WORK/smoke.txt"; LIST="$WORK/smoke.txt"; fi
[ -f "$LIST" ] || { echo "ERROR: no study list at $LIST" >&2; exit 1; }
echo "== list == $LIST ($(grep -cvE '^[[:space:]]*(#|$)' "$LIST" || true) accession(s))"

# ---- emit ------------------------------------------------------------------
echo "== emit =="
RUNS_ROOT="$RUNS_ROOT" RELEASES_ROOT="$RELEASES_ROOT" \
PARTITION="$PARTITION" ACCOUNT="$ACCOUNT" QOS="$QOS" MEM="$MEM" \
THREADS="$THREADS" JOBS="$JOBS" WALLTIME="$WALLTIME" CONCURRENCY="$CONCURRENCY" \
ENGINE="$ENGINE" PUBLISH_FLAGS="$PUBLISH_FLAGS" \
TAXONOMY_REF="$TAXONOMY_REF" IDENTITY_REF="$IDENTITY_REF" \
bash tools/lawrencium-run-batch.sh "$LIST"

# ---- submit ----------------------------------------------------------------
SUBMIT="$WORK/batch/submit.sh"
[ -f "$SUBMIT" ] || { echo "ERROR: emit produced no $SUBMIT" >&2; exit 1; }
echo "== submit header =="
sed -n '1,20p' "$SUBMIT"
echo "== submit =="
sbatch "$SUBMIT"
echo
echo "watch:    squeue -u $USER"
echo "logs:     $WORK/batch/logs"
echo "releases: $RELEASES_ROOT"
