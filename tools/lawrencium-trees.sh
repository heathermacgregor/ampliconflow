#!/bin/bash
# Rebuild the trees for studies whose release has none.
#
#   bash tools/lawrencium-trees.sh          # plan: which studies, and why
#   bash tools/lawrencium-trees.sh --yes    # emit a Slurm array and submit it
#
# Why this exists, and why a restart is the wrong tool: the tree is an annex to a release. A
# study whose tree failed, or whose alignment was lost to a cancelled task, still has a release
# with its table and counts, and the batch worker keeps the run directory, so the tree can be
# added later for the cost of the aligner and the builder rather than the denoise and the
# taxonomy. Restarting the batch instead resets the study: lawrencium-reset.sh quarantines the
# releases AND the cached qc/trim/merge/table artifacts, which is deliberate (skip-if-released
# is only safe when the same code produced what is on disk) and expensive.
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
BATCH_DIR="${BATCH_DIR:-$WORK/batch}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DO_IT=0
[ "${1:-}" = "--yes" ] && DO_IT=1
THREADS="${THREADS:-2}"
PUBLISH_FLAGS="${PUBLISH_FLAGS:---publication}"
PARTITION="${PARTITION:-lr8}"; ACCOUNT="${ACCOUNT:-ac_mak}"; QOS="${QOS:-lr8_normal}"
MEM="${MEM:-16G}"; WALLTIME="${WALLTIME:-04:00:00}"; CONCURRENCY="${CONCURRENCY:-12}"

# The paths the batch used, recorded by lawrencium-go.sh; explicit env still wins.
ROOTS_FILE="${ROOTS_FILE:-$BATCH_DIR/roots.env}"
ENV_RUNS_ROOT="${RUNS_ROOT:-}"; ENV_RELEASES_ROOT="${RELEASES_ROOT:-}"
[ -f "$ROOTS_FILE" ] && . "$ROOTS_FILE"
[ -n "$ENV_RUNS_ROOT" ] && RUNS_ROOT="$ENV_RUNS_ROOT"
[ -n "$ENV_RELEASES_ROOT" ] && RELEASES_ROOT="$ENV_RELEASES_ROOT"
for base in "${SCRATCH:-}" "/global/scratch/users/$USER"; do
  [ -n "$base" ] && [ -d "$base" ] && SCRATCH_BASE="$base" && break
done
RUNS_ROOT="${RUNS_ROOT:-${SCRATCH_BASE:-$WORK}/ampliconflow-runs}"
RELEASES_ROOT="${RELEASES_ROOT:-${SCRATCH_BASE:-$WORK}/ampliconflow-releases}"

TREES_DIR="$BATCH_DIR/trees"
mkdir -p "$TREES_DIR"

# The studies the batch was emitted from: the two halves the launcher writes.
python3 - "$RUNS_ROOT" "$RELEASES_ROOT" "$BATCH_DIR" "$TREES_DIR" <<'PY'
import json, os, sys
from pathlib import Path
runs_root, releases_root, batch_dir, trees_dir = (Path(p) for p in sys.argv[1:5])
lists = [p for p in (batch_dir / "studies-small.txt", batch_dir / "studies-large.txt") if p.is_file()]
if not lists:
    lists = [p for p in (batch_dir / "studies.txt",) if p.is_file()]
studies = []
for path in lists:
    for line in path.read_text().splitlines():
        name = line.split("#", 1)[0].strip()
        if name and name not in studies:
            studies.append(name)

need, already, no_run, no_table = [], 0, 0, 0
for study in studies:
    release = sorted(releases_root.glob(f"{study}-*")) if releases_root.is_dir() else []
    release = [d for d in release if (d / "manifest.json").is_file()]
    if not release:
        continue
    if any((d / "tree" / "tree.nwk").is_file() for d in release):
        already += 1
        continue
    run_dir = runs_root / study
    if not run_dir.is_dir():
        no_run += 1
        continue
    if not (run_dir / "cluster" / "features.fa").is_file():
        no_table += 1
        continue
    need.append(study)

out = Path(trees_dir) / "studies.txt"
out.write_text("".join(f"{s}\n" for s in need))
print(f"releases with a tree already : {already}")
print(f"no run directory to use      : {no_run}")
print(f"run directory without a table: {no_table}")
print(f"to rebuild                   : {len(need)}  -> {out}")
for study in need[:10]:
    print(f"   {study}")
if len(need) > 10:
    print(f"   ... and {len(need) - 10} more")
PY

if [ "$DO_IT" = "0" ]; then
  echo
  echo "plan only. Re-run with --yes to emit the array and submit it."
  exit 0
fi

if [ ! -s "$TREES_DIR/studies.txt" ]; then
  echo "nothing to rebuild"
  exit 0
fi

WORKER="$TREES_DIR/worker.sh"
cat > "$WORKER" <<EOF
#!/bin/bash
# One study per task: align its features, build the tree, re-publish the release.
set -euo pipefail
STUDIES="$TREES_DIR/studies.txt"
ACC=\$(sed -n "\$((SLURM_ARRAY_TASK_ID + 1))p" "\$STUDIES")
[ -n "\$ACC" ] || exit 0
RUNS_ROOT="$RUNS_ROOT"
RELEASES_ROOT="$RELEASES_ROOT"
source "\${CONDA_BASE:-$HOME/miniconda3}/etc/profile.d/conda.sh"
conda activate ampliconflow
export TMPDIR="\${SLURM_TMPDIR:-/opt/tmp}"
RUNDIR="\$RUNS_ROOT/\$ACC"
RELEASE=\$(ls -d "\$RELEASES_ROOT/\$ACC"-* 2>/dev/null | head -1)
nice -n 10 ampflow tree "\$RUNDIR" --threads $THREADS
nice -n 10 ampflow publish "\$RUNDIR" --out "\$RELEASE" $PUBLISH_FLAGS
echo "tree done: \$ACC -> \$RELEASE"
EOF
chmod +x "$WORKER"

SUBMIT="$TREES_DIR/submit.sh"
LAST=$(( $(grep -c . "$TREES_DIR/studies.txt") - 1 ))
{
  echo "#!/bin/bash"
  echo "#SBATCH --job-name=ampflow-trees"
  echo "#SBATCH --array=0-${LAST}%${CONCURRENCY}"
  echo "#SBATCH --cpus-per-task=${THREADS}"
  echo "#SBATCH --time=${WALLTIME}"
  echo "#SBATCH --mem=${MEM}"
  echo "#SBATCH --output=$TREES_DIR/%A_%a.out"
  [ -n "$PARTITION" ] && echo "#SBATCH --partition=${PARTITION}"
  [ -n "$ACCOUNT" ] && echo "#SBATCH --account=${ACCOUNT}"
  [ -n "$QOS" ] && echo "#SBATCH --qos=${QOS}"
  echo "bash $WORKER"
} > "$SUBMIT"

echo "worker: $WORKER"
echo "submit: $SUBMIT"
sbatch "$SUBMIT"
echo "watch: squeue -u $USER   logs: $TREES_DIR"
