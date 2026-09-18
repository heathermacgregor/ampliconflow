#!/bin/bash
# What is the batch doing right now.
#
#   bash tools/lawrencium-status.sh            # jobs, tasks, per-study progress
#   TAIL=20 bash tools/lawrencium-status.sh    # more of each task log
#
# Read-only: it starts nothing and cancels nothing. For a single task, the log file in
# <batch>/logs/<jobid>_<task>.out is the timeline; this prints the tail of the newest ones and
# the stage each task reached.
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
BATCH_DIR="${BATCH_DIR:-$WORK/batch}"
# Where the batch writes: read the roots lawrencium-go.sh recorded, else find the scratch
# base, else $WORK. guessing at one hard-coded path read a leftover directory and reported an
# empty release list while the live one sat elsewhere.
ROOTS_FILE="${ROOTS_FILE:-$BATCH_DIR/roots.env}"
ENV_RUNS_ROOT="${RUNS_ROOT:-}"
ENV_RELEASES_ROOT="${RELEASES_ROOT:-}"
if [ -f "$ROOTS_FILE" ]; then
  # shellcheck disable=SC1090
  . "$ROOTS_FILE"
fi
[ -n "$ENV_RUNS_ROOT" ] && RUNS_ROOT="$ENV_RUNS_ROOT"
[ -n "$ENV_RELEASES_ROOT" ] && RELEASES_ROOT="$ENV_RELEASES_ROOT"
SCRATCH_BASES=()
for base in "${SCRATCH:-}" "/global/scratch/users/$USER" "/global/scratch2/users/$USER" \
            "/global/scratch/$USER" "/scratch/$USER"; do
  [ -n "$base" ] && [ -d "$base" ] && SCRATCH_BASES+=("$base")
done
resolve_root() { # <name> <env value>
  local name="$1" value="${2:-}" candidates=() base candidate
  [ -n "$value" ] && { printf '%s' "$value"; return; }
  for base in "${SCRATCH_BASES[@]}"; do candidates+=("$base/ampliconflow-$name"); done
  candidates+=("$WORK/$name")
  for candidate in "${candidates[@]}"; do
    [ -d "$candidate" ] && [ -n "$(ls -A "$candidate" 2>/dev/null | head -1)" ] && {
      printf '%s' "$candidate"; return; }
  done
  for candidate in "${candidates[@]}"; do [ -d "$candidate" ] && { printf '%s' "$candidate"; return; }; done
  printf '%s' "${candidates[0]}"
}
RUNS_ROOT="$(resolve_root runs "${RUNS_ROOT:-}")"
RELEASES_ROOT="$(resolve_root releases "${RELEASES_ROOT:-}")"
JOB_NAME="${JOB_NAME:-ampflow-batch}"
TAIL="${TAIL:-3}"
LOGS="$BATCH_DIR/logs"

say() { printf '%s\n' "$*"; }

say "== jobs =="
if command -v squeue >/dev/null 2>&1; then
  squeue -u "$USER" -o "%.12i %.20j %.9T %.10M %.6D %R" || true
  JOBS="$(squeue -u "$USER" -h -o '%i %j' | awk -v n="$JOB_NAME" 'index($2, n) == 1 {print $1}')"
  [ -n "$JOBS" ] || say "no queued jobs named $JOB_NAME"
else
  say "squeue is not available here"
fi

if command -v sacct >/dev/null 2>&1 && [ -n "${JOBS:-}" ]; then
  say ""
  say "== accounting (finished and running tasks) =="
  # shellcheck disable=SC2086
  sacct -j "$(echo "$JOBS" | tr '\n' ',' | sed 's/,$//')" \
    --format=JobID%20,JobName%20,State%12,Elapsed,MaxRSS,ExitCode 2>/dev/null | head -25 || true
fi

say ""
say "== task logs ($LOGS) =="
if [ -d "$LOGS" ]; then
  # The newest attempt first: each attempt appends <jobid>_<task>.out and .err files.
  mapfile -t recent < <(ls -t "$LOGS"/*.out 2>/dev/null | head -5)
  if [ "${#recent[@]}" = 0 ]; then
    say "no task logs yet"
  else
    for file in "${recent[@]}"; do
      say "-- $(basename "$file")"
      tail -n "$TAIL" "$file" | sed 's/^/   /'
    done
  fi
  say ""
  say "stage reached, by log (newest attempt):"
  for file in "${recent[@]}"; do
    stage="claimed lock"
    grep -q 'egress to ENA' "$file" && stage="egress checked"
    grep -q 'downloaded ' "$file" && stage="downloading"
    grep -q 'run dada2' "$file" && stage="running (download, qc, trim, denoise)"
    grep -q 'feature table:' "$file" && stage="feature table written"
    grep -q 'run done' "$file" && stage="run done"
    grep -q 'publish ->' "$file" && stage="publishing"
    grep -q 'published' "$file" && stage="published"
    grep -qE 'already released; skip' "$file" && stage="skipped (already released)"
    if grep -qE 'Traceback|Errno 28|FileNotFoundError|enrich failed' "$file"; then
      stage="$stage, LOOK: $(grep -oE 'Traceback|Errno 28|FileNotFoundError|enrich failed' "$file" | head -1)"
    fi
    say "   $(basename "$file"): $stage"
  done
else
  say "no $LOGS yet"
fi

say ""
say "== per-study progress ($RUNS_ROOT) =="
if [ -d "$RUNS_ROOT" ]; then
  found=0
  for rundir in "$RUNS_ROOT"/*/; do
    [ -d "$rundir" ] || continue
    case "$(basename "$rundir")" in _stale-*) continue ;; esac
    marks=""
    [ -d "$rundir/qc" ] && marks="$marks qc"
    [ -d "$rundir/trimmed" ] && marks="$marks trimmed"
    [ -d "$rundir/merged" ] && marks="$marks merged"
    [ -d "$rundir/denoise" ] && marks="$marks denoise"
    [ -f "$rundir/denoise/asvs.fa" ] && marks="$marks asvs"
    [ -d "$rundir/table" ] && marks="$marks table"
    [ -f "$rundir/manifest.json" ] && marks="$marks manifest"
    [ -z "$marks" ] && continue
    found=1
    printf '   %-16s %s\n' "$(basename "$rundir")" "$marks"
  done
  [ "$found" = 0 ] && say "   no study has written anything yet"
else
  say "   $RUNS_ROOT does not exist"
fi

say ""
say "== releases =="
if [ -d "$RELEASES_ROOT" ]; then
  ls -lat "$RELEASES_ROOT" | head -12 | sed 's/^/   /'
  stale="$(find "$RELEASES_ROOT" -maxdepth 1 -name '_stale-*' -type d 2>/dev/null | wc -l)"
  [ "$stale" -gt 0 ] && say "   ($stale quarantined set(s) under _stale-*: the reset moved them, it did not delete them)"
else
  say "   $RELEASES_ROOT does not exist"
fi

say ""
say "== the process itself (needs a shell on the node) =="
if [ -n "${JOBS:-}" ] && command -v srun >/dev/null 2>&1; then
  say "   on one node of the first job:"
  say "     srun --jobid=$(echo "$JOBS" | head -1) --overlap --pty bash -c \\"
  say "       \"ps -u \$USER -o pid,etimes,%cpu,rss,args | grep -E 'Rscript|vsearch|mafft|fasttree|ampflow' | grep -v grep\""
  say "   dada2's own intermediates live in \$SLURM_TMPDIR on that node, so the run directory"
  say "   above is the durable place to watch: denoise/ fills, then asvs.fa and seqtab.tsv."
fi
