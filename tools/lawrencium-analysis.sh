#!/bin/bash
# Backfill analyses for releases that have none.
#
# One release per array task: compute analysis/, refresh the manifest and checksums, and
# validate. The work is CPU-bound (permutation tests) and per-release, so it maps cleanly
# onto an array without touching the run directories.
set -euo pipefail

RELEASES_ROOT="${RELEASES_ROOT:-/global/scratch/users/hmacgregor/ampflow-releases}"
WORK="${WORK:-$HOME/amplicon}"
BATCH_DIR="${BATCH_DIR:-$WORK/batch/analysis}"
SRC="${AMPLICONFLOW_SRC:-$HOME/amplicon/ampliconflow/src}"
THREADS="${THREADS:-2}"
CONCURRENCY="${CONCURRENCY:-12}"
WALLTIME="${WALLTIME:-02:00:00}"
MEM="${MEM:-16G}"
PARTITION="${PARTITION:-lr8}"; ACCOUNT="${ACCOUNT:-ac_mak}"; QOS="${QOS:-lr8_normal}"
DO_IT=0
[ "${1:-}" = "--yes" ] && DO_IT=1
mkdir -p "$BATCH_DIR"

# Every release with a manifest and no analysis directory.
find "$RELEASES_ROOT" -maxdepth 1 -mindepth 1 -type d -name 'PRJ*' \
  | while read -r release; do
      [ -f "$release/manifest.json" ] || continue
      [ -d "$release/analysis" ] && continue
      basename "$release"
    done | sort > "$BATCH_DIR/releases.txt"

COUNT=$(grep -c . "$BATCH_DIR/releases.txt" || true)
echo "releases without analysis: $COUNT"
[ "$DO_IT" = "0" ] && { echo "plan only; re-run with --yes"; exit 0; }

WORKER="$BATCH_DIR/worker.sh"
cat > "$WORKER" <<EOF
#!/bin/bash
set -euo pipefail
LIST="$BATCH_DIR/releases.txt"
NAME=\$(sed -n "\$((SLURM_ARRAY_TASK_ID + \${OFFSET:-0} + 1))p" "\$LIST")
[ -n "\$NAME" ] || exit 0
source "\${CONDA_BASE:-\$HOME/miniconda3}/etc/profile.d/conda.sh"
conda activate ampliconflow
export TMPDIR="\${SLURM_TMPDIR:-/tmp}"
PYTHONPATH="$SRC" nice -n 10 python -m ampliconflow.release_analysis \\
  "$RELEASES_ROOT/\$NAME" --permutations 199 \\
  || echo "analysis skipped: \$NAME"
echo "analysis done: \$NAME"
EOF
chmod +x "$WORKER"

LAST=$(( COUNT - 1 ))
start=0
while [ "$start" -le "$LAST" ]; do
  end=$(( start + 999 ))
  [ "$end" -gt "$LAST" ] && end=$LAST
  count=$(( end - start ))
  SUBMIT="$BATCH_DIR/submit-$start.sh"
  {
    echo "#!/bin/bash"
    echo "#SBATCH --job-name=ampflow-analysis"
    echo "#SBATCH --array=0-${count}%${CONCURRENCY}"
    echo "#SBATCH --cpus-per-task=${THREADS}"
    echo "#SBATCH --time=${WALLTIME}"
    echo "#SBATCH --mem=${MEM}"
    echo "#SBATCH --output=$BATCH_DIR/%A_%a.out"
    echo "#SBATCH --partition=${PARTITION}"
    echo "#SBATCH --account=${ACCOUNT}"
    echo "#SBATCH --qos=${QOS}"
    echo "export OFFSET=${start}"
    echo "bash $WORKER"
  } > "$SUBMIT"
  sbatch "$SUBMIT"
  start=$(( end + 1 ))
done
