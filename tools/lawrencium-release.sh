#!/bin/bash
# Launch the ampliconflow release batch on Lawrencium (LBNL).
#
#   bash ampliconflow_release.sh                 # the full release_01.txt list
#   SMOKE=1 bash ampliconflow_release.sh         # one study first (PRJEB69514)
#   ENGINE=dada2 bash ampliconflow_release.sh    # publication ASV engine
#   PUBLISH_FLAGS=--publication bash ampliconflow_release.sh   # strict release gate
#
# Safe to re-run: a study that already has a release is skipped by the worker.
set -euo pipefail

# ---- knobs -----------------------------------------------------------------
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
# Taxonomy needs labels, so it takes SILVA (full-length, positional ranks).
TAXONOMY_REF="${TAXONOMY_REF:-silva}"
# Identity only asks whether a read is 16S, and the GSR full-length sequences are far smaller.
IDENTITY_REF="${IDENTITY_REF:-gsr-full}"
PUBLISH_FLAGS="${PUBLISH_FLAGS:-}"
# Runs are the space hog (a 384-run study downloads a lot of FASTQ), and $HOME on
# Lawrencium is a small quota'd filesystem. Point these at scratch/NFS, not at $HOME.
RUNS_ROOT="${RUNS_ROOT:-$WORK/runs}"
RELEASES_ROOT="${RELEASES_ROOT:-$WORK/releases}"

# ---- 0. conda + env --------------------------------------------------------
mkdir -p "$WORK"
command -v conda >/dev/null 2>&1 || {
  for p in "$HOME/miniconda3" "$HOME/miniconda" "$HOME/anaconda3" /opt/conda; do
    [ -f "$p/etc/profile.d/conda.sh" ] && . "$p/etc/profile.d/conda.sh" && break
  done
}
command -v conda >/dev/null 2>&1 || {
  echo "ERROR: conda not found. module load conda (or install miniconda in \$HOME)." >&2; exit 1; }
CONDA_BASE="$(conda info --base)"
. "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$ENV_NAME" 2>/dev/null || {
  echo "ERROR: no conda env '$ENV_NAME'. Run: bash $REPO_DIR/tools/lawrencium-setup.sh" >&2; exit 1; }
command -v ampflow >/dev/null 2>&1 || {
  echo "ERROR: ampflow missing from '$ENV_NAME'. Run: bash $REPO_DIR/tools/lawrencium-setup.sh" >&2; exit 1; }
command -v vsearch >/dev/null 2>&1 || echo "WARNING: vsearch not on PATH in '$ENV_NAME'"
echo "== environment =="
ampflow --version
echo "conda base: $CONDA_BASE"

# ---- 1. code ---------------------------------------------------------------
[ -d "$REPO_DIR/.git" ] || { echo "ERROR: no repo at $REPO_DIR (run tools/lawrencium-setup.sh)." >&2; exit 1; }
cd "$REPO_DIR"
git pull --ff-only
git log --oneline -1

# ---- 2. list ---------------------------------------------------------------
if [ "$SMOKE" = "1" ]; then printf 'PRJEB69514\n' > "$WORK/smoke.txt"; LIST="$WORK/smoke.txt"; fi
[ -f "$LIST" ] || { echo "ERROR: no study list at $LIST" >&2; exit 1; }
echo "== list == $LIST ($(grep -cvE '^[[:space:]]*(#|$)' "$LIST" || true) accession(s))"

# ---- 3. references ---------------------------------------------------------
# The worker aborts when a reference is missing, so fetch what this release needs on the login
# node first (srun rejects the batch qos, and this is a small download).
status="$(ampflow refs taxonomy status || true)"
for ref in "$TAXONOMY_REF" "$IDENTITY_REF"; do
  if printf '%s\n' "$status" | grep -qE "^  $ref +present"; then
    echo "  $ref present"
  else
    echo "  fetching $ref"
    ampflow refs taxonomy fetch "$ref"
  fi
done

# ---- 4. emit ---------------------------------------------------------------
case "$RUNS_ROOT" in
  "$HOME"/*) echo "WARNING: RUNS_ROOT=$RUNS_ROOT is under \$HOME (quota'd). Use scratch." >&2 ;;
esac
echo "== emit =="
PARTITION="$PARTITION" ACCOUNT="$ACCOUNT" QOS="$QOS" MEM="$MEM" \
THREADS="$THREADS" JOBS="$JOBS" WALLTIME="$WALLTIME" CONCURRENCY="$CONCURRENCY" \
ENGINE="$ENGINE" TAXONOMY_REF="$TAXONOMY_REF" IDENTITY_REF="$IDENTITY_REF" \
PUBLISH_FLAGS="$PUBLISH_FLAGS" RUNS_ROOT="$RUNS_ROOT" RELEASES_ROOT="$RELEASES_ROOT" \
bash tools/lawrencium-run-batch.sh "$LIST"

# ---- 5. header, then submit ------------------------------------------------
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
