#!/bin/bash
# Run the whole post-legacy study list on Lawrencium: fetch the references, emit the array,
# and (with SUBMIT=1) submit it. Idempotent: the worker skips a study that is already
# released, so re-running only picks up what is missing.
#
#   bash tools/lawrencium-run-all.sh            # emit, then print the submit line
#   SUBMIT=1 bash tools/lawrencium-run-all.sh   # emit and sbatch
#
# Env knobs: WORK LIST PARTITION ACCOUNT QOS MEM THREADS JOBS WALLTIME CONCURRENCY
#            TAXONOMY_REF IDENTITY_REF
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
REPO="$WORK/ampliconflow"
LIST="${LIST:-$REPO/tools/studies_post_microbeatlas.txt}"
PARTITION="${PARTITION:-lr8}"
ACCOUNT="${ACCOUNT:-ac_mak}"
QOS="${QOS:-lr8_normal}"
MEM="${MEM:-32G}"
THREADS="${THREADS:-4}"
JOBS="${JOBS:-4}"
WALLTIME="${WALLTIME:-24:00:00}"
CONCURRENCY="${CONCURRENCY:-24}"
# RF-1, one policy for both entry points: a full-length reference for the taxonomy ranks, and
# a full-length comparability reference that every release can share (it also anchors the
# region span). GSR is a subregion reference and is not used by default here.
TAXONOMY_REF="${TAXONOMY_REF:-silva}"    # full length, positional ranks
IDENTITY_REF="${IDENTITY_REF:-gsr-full}" # full length, small: detection + the span anchor
ENGINE="${ENGINE:-vsearch}"              # vsearch (fast) or dada2 (publication-grade ASV)

cd "$REPO"
git pull --ff-only || true

if ! command -v conda >/dev/null 2>&1; then
  for prefix in "$HOME/miniconda3" "$HOME/miniconda" "$HOME/anaconda3" /opt/conda; do
    if [ -f "$prefix/etc/profile.d/conda.sh" ]; then
      # shellcheck disable=SC1091
      source "$prefix/etc/profile.d/conda.sh"
      break
    fi
  done
fi
CONDA_BASE="$(conda info --base)"
# shellcheck disable=SC1091
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate ampliconflow
ampflow --version

# A dada2 Rscript lets --engine dada2 run; auto-detect one under the active conda base.
DADA2_ENV="${DADA2_ENV:-dada2}"
DADA2_RSCRIPT="${DADA2_RSCRIPT:-$CONDA_BASE/envs/$DADA2_ENV/bin/Rscript}"
[ -x "$DADA2_RSCRIPT" ] || DADA2_RSCRIPT=""

echo "== references =="
status="$(ampflow refs taxonomy status || true)"
for ref in "$TAXONOMY_REF" "$IDENTITY_REF"; do
  if printf '%s\n' "$status" | grep -qE "^  $ref +present"; then
    echo "  $ref present"
  else
    echo "  fetching $ref"
    ampflow refs taxonomy fetch "$ref"
  fi
done

echo "== emit =="
count=$(grep -cvE '^[[:space:]]*(#|$)' "$LIST")
echo "list: $LIST ($count studies)"
dada2_arg=()
[ -n "$DADA2_RSCRIPT" ] && dada2_arg=(--dada2-rscript "$DADA2_RSCRIPT")
echo "engine: $ENGINE  dada2 Rscript: ${DADA2_RSCRIPT:-<none>}"
ampflow batch emit "$LIST" \
  --out "$WORK/batch" \
  --runs-root "$WORK/runs" \
  --releases-root "$WORK/releases" \
  --activate "$CONDA_BASE" \
  --partition "$PARTITION" \
  --account "$ACCOUNT" \
  --qos "$QOS" \
  --mem "$MEM" \
  --concurrency "$CONCURRENCY" \
  --engine "$ENGINE" \
  "${dada2_arg[@]+"${dada2_arg[@]}"}" \
  --threads "$THREADS" --jobs "$JOBS" \
  --time "$WALLTIME" \
  --taxonomy-ref "$TAXONOMY_REF" \
  --run-flags "--identity-ref $IDENTITY_REF"

echo
echo "batch: $WORK/batch   (studies.txt, worker.sh, submit.sh, logs/, locks/)"
if [ "${SUBMIT:-0}" = "1" ]; then
  sbatch "$WORK/batch/submit.sh"
else
  echo "review $WORK/batch/submit.sh, then submit with:"
  echo "  sbatch $WORK/batch/submit.sh"
  echo "or re-run this with SUBMIT=1"
fi
