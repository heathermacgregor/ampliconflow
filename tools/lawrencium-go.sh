#!/bin/bash
# One command to run the release batch on Lawrencium:
#   cd ~/amplicon/ampliconflow && git pull --ff-only && bash tools/lawrencium-go.sh
#
# Pull before you run: the pull replaces this script, and a shell that reads a script
# while the file changes under it is a footgun. It is still one command after the pull.
#
# It does everything a person would otherwise type by hand, in order:
#   1. the repo (a fast-forward pull)
#   2. the environment (tools/lawrencium-setup.sh, which installs only what is missing:
#      the conda env, the package with [publish], vsearch, poppler, and the dada2 env)
#   3. stale jobs from an earlier attempt, cancelled if they are still queued
#   4. a filesystem with room, keeping state/runs/releases OFF the quota'd $HOME
#   5. a restart's old batch: when the commit changed since the last submit, when output
#      exists with no commit recorded, or with RESET=1, the old array is cancelled and the
#      old releases and cached qc/feature artifacts are quarantined under _stale-<stamp>/
#      (see tools/lawrencium-reset.sh). The downloaded reads stay, so nothing is
#      re-downloaded from ENA
#   6. the references the worker cannot run without
#   7. the batch, emitted and submitted
#
# Safe to re-run: a study that already has a release is skipped, the references are reused,
# and every install step checks before it acts. A study that fails the publication gate is
# refused (that is the point of the gate); the array keeps going.
#
# Which is why a restart has to clear the old outputs itself: skip-if-released and
# reuse-if-present are only safe when the code that produced them is the code running now. Do
# that by pulling first (step 5 notices the commit changed), or with RESET=1 to force it.
#
# The full list:  bash tools/lawrencium-go.sh
# One study:      SMOKE=1 bash tools/lawrencium-go.sh
# Faster OTUs:    ENGINE=vsearch bash tools/lawrencium-go.sh
# Looser gate:    PUBLISH_FLAGS= bash tools/lawrencium-go.sh
# Force a reset:  RESET=1 bash tools/lawrencium-go.sh
# Spare newer:    SINCE='2026-09-15 16:42' RESET=1 bash tools/lawrencium-go.sh
# Keep list order: SORT=0 bash tools/lawrencium-go.sh
# Own costs file:  COSTS=/path/to/study-costs.tsv bash tools/lawrencium-go.sh
# Order by bases:   SORT_KEY=base_count bash tools/lawrencium-go.sh
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
# Where the emitted batch, its logs and its locks live. Under the repo by default (tiny text
# files, and the first place anyone looks when a task fails); set it to scratch if the home
# quota is the thing that hurts: BATCH_DIR=/global/scratch/users/$USER/amplicon-batch
BATCH_DIR="${BATCH_DIR:-$WORK/batch}"
# The Slurm job name the array is submitted under; the reset cancels by it, and the
# worker names its locks under it. Must be set: the reset call below expands it under
# `set -u`, and an unset name stopped the script right there, before the references.
JOB_NAME="${JOB_NAME:-ampflow-batch}"
REPO_DIR="${REPO_DIR:-$WORK/ampliconflow}"
ENV_NAME="${ENV_NAME:-ampliconflow}"
LIST="${LIST:-$WORK/release_01.txt}"
SMOKE="${SMOKE:-0}"
PARTITION="${PARTITION:-lr8}"
ACCOUNT="${ACCOUNT:-ac_mak}"
QOS="${QOS:-lr8_normal}"
MEM="${MEM:-64G}"
THREADS="${THREADS:-8}"
JOBS="${JOBS:-8}"
WALLTIME="${WALLTIME:-48:00:00}"   # 24h tasks were hitting the wall on the long tail
CONCURRENCY="${CONCURRENCY:-24}"
# One enrich lookup (the paper search) ran 3.7 h on the last batch and held the whole task.
# The worker kills it after this many seconds and carries on to publish.
ENRICH_TIMEOUT="${ENRICH_TIMEOUT:-1800}"
# Small studies and long studies want opposite shapes: a small study is overhead-bound and
# wants many slots per node, a long one is read-bound and wants the cores. The sorted list is
# cut at SPLIT_READS and each half is emitted as its own array, sharing one lock dir and one
# log dir. SMALL_*/LARGE_* override either side.
SPLIT_READS="${SPLIT_READS:-100000000}"
SMALL_THREADS="${SMALL_THREADS:-4}"; SMALL_JOBS="${SMALL_JOBS:-4}"; SMALL_MEM="${SMALL_MEM:-32G}"
SMALL_CONCURRENCY="${SMALL_CONCURRENCY:-24}"; SMALL_WALLTIME="${SMALL_WALLTIME:-$WALLTIME}"
LARGE_THREADS="${LARGE_THREADS:-8}"; LARGE_JOBS="${LARGE_JOBS:-8}"; LARGE_MEM="${LARGE_MEM:-64G}"
LARGE_CONCURRENCY="${LARGE_CONCURRENCY:-6}"; LARGE_WALLTIME="${LARGE_WALLTIME:-$WALLTIME}"
# Publication-grade by default: DADA2 is the ASV standard (docs/build-vs-adopt.md) and the
# strict release gate is what makes a release safe to combine.
ENGINE="${ENGINE:-dada2}"
PUBLISH_FLAGS="${PUBLISH_FLAGS---publication}"
# Keep only the reads that align to the identity reference: a multilocus run passes the
# run-level 16S check while carrying ITS/18S/COI reads, and those become features of their own
# if they reach the denoiser. READ_FILTER=0 to turn it off (it aligns every read).
READ_FILTER="${READ_FILTER:-1}"
REFS="${REFS:-silva gsr-full}"
# Leftovers from the 2026-09-14 attempt; cancelled only if they are still in the queue.
# Extra job ids to cancel, for leftovers whose job name is not $JOB_NAME. The reset
# below already cancels every job named $JOB_NAME, so this starts empty.
STALE_JOBS="${STALE_JOBS:-}"
SKIP_SETUP="${SKIP_SETUP:-0}"

# ---- 1. code ----------------------------------------------------------------
[ -d "$REPO_DIR/.git" ] || { echo "ERROR: no repo at $REPO_DIR" >&2; exit 1; }
cd "$REPO_DIR"
git pull --ff-only
git log --oneline -1

# ---- 2. environment, one idempotent pass ------------------------------------
# Before the checks below, because on a fresh login node they are exactly what is missing.
if [ "$SKIP_SETUP" = "1" ]; then
  echo "== setup == skipped (SKIP_SETUP=1)"
else
  echo "== setup =="
  bash "$REPO_DIR/tools/lawrencium-setup.sh"
fi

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
conda activate "$ENV_NAME"
command -v ampflow >/dev/null 2>&1 || {
  echo "ERROR: ampflow missing from '$ENV_NAME'." >&2; exit 1; }
ampflow --version

DADA2_ENV="${DADA2_ENV:-dada2}"
DADA2_RSCRIPT="${DADA2_RSCRIPT:-$CONDA_BASE/envs/$DADA2_ENV/bin/Rscript}"
[ -x "$DADA2_RSCRIPT" ] || DADA2_RSCRIPT=""
if [ "$ENGINE" = "dada2" ] && [ -z "$DADA2_RSCRIPT" ]; then
  echo "ERROR: --engine dada2 needs an Rscript with dada2 installed; see tools/lawrencium-setup.sh" >&2
  exit 1
fi
echo "engine: $ENGINE  dada2 Rscript: ${DADA2_RSCRIPT:-<none>}  publish flags: ${PUBLISH_FLAGS:-<none>}"

# ---- 3. stale jobs ---------------------------------------------------------
for job in $STALE_JOBS; do
  if squeue -h -j "$job" -u "$USER" 2>/dev/null | grep -q .; then
    echo "cancelling stale job $job"
    scancel "$job"
  fi
done

# ---- 4. a filesystem with room, never $HOME ---------------------------------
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

# Record the paths this batch uses. The read-only tools (lawrencium-projects.sh,
# lawrencium-status.sh) read this file instead of guessing at $WORK/runs, which is a leftover
# from before runs and releases moved off the quota'd $HOME: guessing there reported "done: 0"
# while the live releases sat on scratch.
ROOTS_FILE="$BATCH_DIR/roots.env"
mkdir -p "$BATCH_DIR"
cat > "$ROOTS_FILE" <<EOF
# Written by tools/lawrencium-go.sh. The paths this batch uses.
WORK=$WORK
BATCH_DIR=$BATCH_DIR
STATE=$STATE
RUNS_ROOT=$RUNS_ROOT
RELEASES_ROOT=$RELEASES_ROOT
JOB_NAME=$JOB_NAME
BASE=$BASE
EOF
echo "roots=$ROOTS_FILE"

# ---- 5. a restart clears the previous batch first --------------------------
# The array skips a study that already has a release, and the pipeline reuses a cached qc
# report or feature table, so a code change would leave the old results in place. When the
# commit changed since the last submit (or RESET=1), cancel the old array and quarantine the
# old releases and cached artifacts. Reads are kept, so nothing is re-downloaded.
MARKER="$BATCH_DIR/.last-commit"
HEAD_NOW="$(git rev-parse --short HEAD)"
PREV="$(cat "$MARKER" 2>/dev/null || true)"
# What a previous run left on disk, ignoring the quarantine. A release pins its study
# ("already released; skip") and a cached qc report or feature table pins the rest, so
# anything on disk that this code did not make must be cleared rather than skipped.
EXISTING=""
for root in "$RELEASES_ROOT" "$RUNS_ROOT"; do
  [ -d "$root" ] || continue
  [ -n "$(find "$root" -maxdepth 1 -mindepth 1 -not -name '_stale-*' -print -quit 2>/dev/null)" ] \
    && EXISTING="${EXISTING} ${root##*/}"
done
# Reset when asked, when the code changed, or when there is output on disk whose producer
# was never recorded: the last case is a batch emitted by hand (no marker), and skipping
# it would leave the old results in place forever.
RESET_REASON=""
if [ "${RESET:-0}" = "1" ]; then
  RESET_REASON="RESET=1"
elif [ -n "$PREV" ] && [ "$PREV" != "$HEAD_NOW" ]; then
  RESET_REASON="the code changed: $PREV -> $HEAD_NOW"
elif [ -z "$PREV" ] && [ -n "$EXISTING" ]; then
  RESET_REASON="no commit recorded for the output on disk (${EXISTING# }); rebuilding it on $HEAD_NOW"
fi
if [ -n "$RESET_REASON" ]; then
  echo "== reset =="
  echo "$RESET_REASON"
  WORK="$WORK" RUNS_ROOT="$RUNS_ROOT" RELEASES_ROOT="$RELEASES_ROOT" LOCKS_ROOT="$BATCH_DIR/locks" \
    SINCE="${SINCE:-}" bash "$REPO_DIR/tools/lawrencium-reset.sh" --yes
else
  echo "== reset == outputs kept (commit ${HEAD_NOW} recorded and unchanged; RESET=1 to rebuild)"
fi
# Cancelling our own queued array is always right before submitting another one: the last
# three restarts left four arrays running at once, because the reset only acts when the commit
# changes, and two arrays on the same list can only duplicate work (the study lock stops the
# double processing, not the duplicate scheduling). Outputs are untouched here.
WORK="$WORK" RUNS_ROOT="$RUNS_ROOT" RELEASES_ROOT="$RELEASES_ROOT" LOCKS_ROOT="$BATCH_DIR/locks" \
  BATCH_DIR="$BATCH_DIR" JOB_NAME="$JOB_NAME" \
  bash "$REPO_DIR/tools/lawrencium-reset.sh" --jobs-only

# ---- 6. references (the worker cannot run without them) ---------------------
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
# Identity only asks whether a read is 16S, and the region span anchors on the same file, so
# it takes the GSR full-length UDB (90,231 sequences, no labels needed) because it is far
# smaller than SILVA and 24 tasks align at once. SILVA is the fallback.
IDENTITY_REF="$(ls "$STATE"/refs/gsr-full.udb 2>/dev/null | head -1 || true)"
[ -n "$IDENTITY_REF" ] || IDENTITY_REF="$(ls "$STATE"/refs/gsr-full.fasta 2>/dev/null | head -1 || true)"
[ -n "$IDENTITY_REF" ] || IDENTITY_REF="$(ls "$STATE"/refs/silva-138.2.sintax.udb "$STATE"/refs/silva-138.2.sintax.fasta 2>/dev/null | head -1 || true)"
echo "taxonomy ref: ${TAXONOMY_REF:-<missing>}"
echo "identity ref: ${IDENTITY_REF:-<missing>}"

# Never submit a batch the worker cannot run: a missing reference fails every task in a row.
if [ -z "$TAXONOMY_REF" ] || [ -z "$IDENTITY_REF" ]; then
  echo "ERROR: a reference is missing, so the batch was NOT submitted." >&2
  echo "  taxonomy: ${TAXONOMY_REF:-<missing>}" >&2
  echo "  identity: ${IDENTITY_REF:-<missing>}" >&2
  echo "  refs dir: $STATE/refs" >&2
  exit 1
fi

# The anchored region span reads the primer offsets off the fasta beside the identity
# reference (qc/ecframe.py). Without it the region comes back `unknown`, not wrong, but the
# whole point of the wiring is lost, so say so loudly.
case "$IDENTITY_REF" in
  *.udb) SPAN_FASTA="${IDENTITY_REF%.udb}.fasta" ;;
  *)     SPAN_FASTA="$IDENTITY_REF" ;;
esac
if [ -f "$SPAN_FASTA" ]; then
  echo "span fasta:  $SPAN_FASTA"
  # Build the primer-offset index here, once, on the login node. Every worker needs it and it
  # is derived from a 135 MB fasta; twenty-four workers each building it into their own tmp is
  # the kind of thing that makes a different task fail every run. A study with the region
  # unknown for 0% of its runs reached a published table that way.
  echo "== span index =="
  python -c "
import sys
from ampliconflow.qc import ecframe
index = ecframe.index_path(sys.argv[1])
if index.exists():
    print('frames index present:', index)
else:
    ecframe.ensure_index_for(sys.argv[1])
    print('frames index built:', index)
print('reference sequences indexed:', len(ecframe.load_index(ecframe.index_path(sys.argv[1]))))
" "$SPAN_FASTA" || {
    echo "ERROR: the primer-offset index could not be built for $SPAN_FASTA." >&2
    echo "       Without it the anchored region span comes back unknown for every run," >&2
    echo "       which splits a study's method groups on chemistry guesses instead." >&2
    exit 1
  }
else
  echo "ERROR: no reference fasta beside the identity reference ($SPAN_FASTA)." >&2
  echo "       The anchored region span cannot work without it; fetch the reference again" >&2
  echo "       (ampflow refs taxonomy fetch gsr-full) before submitting." >&2
  exit 1
fi

# ---- 7. tree tools (the release's alignment and phylogeny) ------------------
# A release without a tree is still a release, but UniFrac-style work then needs one built by
# hand, so the batch says up front whether it can ship one.
if command -v mafft >/dev/null 2>&1 && command -v fasttree >/dev/null 2>&1; then
  echo "tree tools: mafft $(mafft --version 2>&1 | head -1), fasttree $(fasttree -help 2>&1 | head -1)"
else
  echo "WARNING: mafft/fasttree are missing, so no release will carry a tree." >&2
  echo "         bash tools/lawrencium-setup.sh installs them (bioconda)." >&2
fi

# ---- 8. list ---------------------------------------------------------------
if [ "$SMOKE" = "1" ]; then printf 'PRJEB69514\n' > "$WORK/smoke.txt"; LIST="$WORK/smoke.txt"; fi
[ -f "$LIST" ] || { echo "ERROR: no study list at $LIST" >&2; exit 1; }
echo "== list == $LIST ($(grep -cvE '^[[:space:]]*(#|$)' "$LIST" || true) accession(s))"

# ---- 8b. order: the cheapest studies first ---------------------------------
# The worker takes one line per array task by index (worker.sh reads line
# SLURM_ARRAY_TASK_ID+1), so the list order is the run order. Cost tracks reads, not
# samples (trimming and the read filter process the full depth), so the list is sorted by
# read_count, low to high: the short studies take the first tasks and the long ones the
# last, and the array drains steadily instead of ending on a long tail. The costs ship in
# tools/study-costs.tsv (study<TAB>sample_count<TAB>run_count<TAB>read_count<TAB>base_count,
# summed from ENA read_run). SORT=0 keeps the list order; SORT_KEY picks another column
# (sample_count, run_count, base_count); COSTS=/path/to/table.tsv overrides the file.
SORT="${SORT:-1}"
SORT_KEY="${SORT_KEY:-read_count}"
COSTS="${COSTS:-$REPO_DIR/tools/study-costs.tsv}"
if [ "$SORT" = "1" ]; then
  if [ -f "$COSTS" ]; then
    kcol=$(awk -F'\t' -v k="$SORT_KEY" 'NR==1 { for (i=1;i<=NF;i++) if ($i==k) print i }' "$COSTS")
    if [ -n "$kcol" ]; then
      SORTED="$BATCH_DIR/studies-sorted.txt"
      mkdir -p "$BATCH_DIR"
      awk -F'\t' -v kcol="$kcol" '
        FNR==NR { if ($1 ~ /^[A-Za-z]/) c[$1]=$kcol+0; next }
        /^[[:space:]]*#/ { next }
        /^[[:space:]]*$/  { next }
        { a=$1; gsub(/[[:space:]]/,"",a); if (a=="") next;
          n=(a in c && c[a] > 0) ? c[a] : 1e18;   # 0 reads = ENA has not counted it, not free
          printf "%020d\t%s\n", n, a }
      ' "$COSTS" "$LIST" | sort -k1,1n -k2,2 | cut -f2 > "$SORTED" || true
      if [ -s "$SORTED" ]; then
        n_sorted=$(grep -cvE '^[[:space:]]*(#|$)' "$SORTED" || true)
        echo "== order == cheapest first by $SORT_KEY ($n_sorted studies; table: $COSTS)"
        echo "   first: $(head -1 "$SORTED" 2>/dev/null)"
        echo "   last:  $(tail -1 "$SORTED" 2>/dev/null)"
        LIST="$SORTED"
      else
        echo "WARNING: the sorted list came out empty; keeping $LIST" >&2
      fi
    else
      echo "WARNING: no '$SORT_KEY' column in $COSTS; keeping the list order" >&2
    fi
  else
    echo "WARNING: no cost table at $COSTS; keeping the list order" >&2
  fi
else
  echo "== order == kept ($SORT=0)"
fi

# ---- 8c. split: short studies and long studies get their own array ---------
# The list is already sorted cheapest-first. Cut it at SPLIT_READS: the cheap half is
# overhead-bound (activate the env, load the references, start DADA2, look up the paper) and
# gains nothing from many cores, so it runs many-small; the expensive half is read-bound and
# gets the cores. A study is in exactly one half, so one lock directory serves both.
SMALL_LIST="$BATCH_DIR/studies-small.txt"
LARGE_LIST="$BATCH_DIR/studies-large.txt"
if [ -f "$COSTS" ] && [ -s "${SORTED:-}" ]; then
  : > "$SMALL_LIST"
  : > "$LARGE_LIST"
  awk -F'\t' -v kcol="$kcol" -v cutoff="$SPLIT_READS" -v small="$SMALL_LIST" -v large="$LARGE_LIST" '
    FNR==NR { if ($1 ~ /^[A-Za-z]/) c[$1]=$kcol+0; next }
    { a=$1; gsub(/[[:space:]]/,"",a); if (a=="") next;
      n=(a in c && c[a] > 0) ? c[a] : 1e18;   # 0 reads = ENA has not counted it, not cheap
      if (n <= cutoff) print a > small; else print a > large }
  ' "$COSTS" "$SORTED"
  echo "== split == <= $SPLIT_READS reads: small ${SMALL_THREADS}x${SMALL_JOBS}c/$SMALL_CONCURRENCY, else large ${LARGE_THREADS}x${LARGE_JOBS}c/$LARGE_CONCURRENCY"
  echo "   small: $(grep -cvE '^[[:space:]]*$' "$SMALL_LIST" || true) study(ies)"
  echo "   large: $(grep -cvE '^[[:space:]]*$' "$LARGE_LIST" || true) study(ies)"
else
  echo "WARNING: no cost table or no sorted list, so no small/large split; one array" >&2
  cp "$LIST" "$LARGE_LIST"
  : > "$SMALL_LIST"
fi

# ---- 9. emit ---------------------------------------------------------------
LOCKS_DIR="$BATCH_DIR/locks"
LOGS_DIR="$BATCH_DIR/logs"
mkdir -p "$LOCKS_DIR" "$LOGS_DIR"
emit_side() {  # list out_dir threads jobs mem concurrency walltime label
  echo "== emit $7 == $1 -> $2"
  RUNS_ROOT="$RUNS_ROOT" RELEASES_ROOT="$RELEASES_ROOT" \
  BATCH_DIR="$2" LOCK_DIR="$LOCKS_DIR" LOG_DIR="$LOGS_DIR" \
  JOB_NAME="$JOB_NAME-$7" PARTITION="$PARTITION" ACCOUNT="$ACCOUNT" QOS="$QOS" \
  MEM="$5" THREADS="$3" JOBS="$4" WALLTIME="$8" CONCURRENCY="$6" \
  ENGINE="$ENGINE" PUBLISH_FLAGS="$PUBLISH_FLAGS" DADA2_RSCRIPT="$DADA2_RSCRIPT" \
  READ_FILTER="$READ_FILTER" ENRICH_TIMEOUT="$ENRICH_TIMEOUT" \
  TAXONOMY_REF="$TAXONOMY_REF" IDENTITY_REF="$IDENTITY_REF" \
  bash tools/lawrencium-run-batch.sh "$1"
}
if [ -s "$SMALL_LIST" ]; then
  emit_side "$SMALL_LIST" "$BATCH_DIR/small" "$SMALL_THREADS" "$SMALL_JOBS" "$SMALL_MEM" "$SMALL_CONCURRENCY" small "$SMALL_WALLTIME"
fi
if [ -s "$LARGE_LIST" ]; then
  emit_side "$LARGE_LIST" "$BATCH_DIR/large" "$LARGE_THREADS" "$LARGE_JOBS" "$LARGE_MEM" "$LARGE_CONCURRENCY" large "$LARGE_WALLTIME"
fi

# ---- 10. submit ------------------------------------------------------------
SUBMITS=()
if [ -s "$SMALL_LIST" ]; then SUBMITS+=("$BATCH_DIR/small/submit.sh"); fi
if [ -s "$LARGE_LIST" ]; then SUBMITS+=("$BATCH_DIR/large/submit.sh"); fi
if [ "${#SUBMITS[@]}" -eq 0 ]; then echo "ERROR: emit produced no submit.sh" >&2; exit 1; fi
for SUBMIT in "${SUBMITS[@]}"; do
  if [ ! -f "$SUBMIT" ]; then echo "ERROR: no $SUBMIT" >&2; exit 1; fi
  echo "== submit header ($SUBMIT) =="
  sed -n '1,20p' "$SUBMIT"
  echo "== submit =="
  sbatch "$SUBMIT"
done
# Remember which code this batch was submitted with: the next run compares it and resets the
# old outputs when it changed.
mkdir -p "$BATCH_DIR"
echo "$HEAD_NOW" > "$MARKER"
echo
echo "watch:    squeue -u $USER"
echo "logs:     $LOGS_DIR"
echo "releases: $RELEASES_ROOT"
