#!/bin/bash
# Clear a previous batch before restarting it.
#
#   bash tools/lawrencium-reset.sh          # plan only: lists what it would do, changes nothing
#   bash tools/lawrencium-reset.sh --yes    # cancel the old array and quarantine old outputs
#
# Why each part:
#   * the old array is cancelled by job name, so a restarted array cannot race an old worker
#     over the same study (the worker takes a lock, and two owners is a mess);
#   * a study's **release directory** is moved aside, because the array skips a study that
#     already has one ("already released; skip"), so a stale release would pin the old result
#     forever;
#   * a study's **derived artifacts** (qc reports, trim, merge, groups, table, manifest) are
#     moved aside, because the corrected region/chemistry calls, the identity verdict and the
#     feature tables are exactly what a cached copy would keep from the old code;
#   * the **downloaded reads stay in place**, so nothing is re-downloaded from ENA;
#   * stale lock directories are cleared when their owner job is gone (the worker does this
#     itself, but a cancelled array should not have to rely on that).
#
# Nothing is deleted: everything moved goes under <root>/_stale-<stamp>/. Move it back by hand
# to undo, or use SINCE to spare outputs that the current code already produced.
#
# Env: WORK, RUNS_ROOT, RELEASES_ROOT, LOCKS_ROOT, JOB_NAME, SINCE (a `find -newermt` time,
# e.g. SINCE='2026-09-15 16:42'), STALE_KEEP=0 to delete instead of quarantining.
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
RUNS_ROOT="${RUNS_ROOT:-$WORK/runs}"
RELEASES_ROOT="${RELEASES_ROOT:-$WORK/releases}"
LOCKS_ROOT="${LOCKS_ROOT:-$WORK/batch/locks}"
JOB_NAME="${JOB_NAME:-ampflow-batch}"
SINCE="${SINCE:-}"
STALE_KEEP="${STALE_KEEP:-1}"
STAMP="$(date +%Y%m%d-%H%M%S)"
# The artifacts a study's run directory keeps from a previous code version. The reads are not
# in this list on purpose: they are the download, and the download does not change.
# The real directory names, from pipeline.py: qc, trimmed, merged. `trim` was a typo, and it
# meant a reset quarantined the QC reports, the merges and the manifest while leaving the
# trimmed reads behind, so a study looked half-processed and its trimmed reads (which follow
# from the primer and region calls that changed) were kept.
DERIVED=(qc trimmed merged groups table manifest.json footprint.json counts.parquet)

DO=0
JOBS_ONLY=0
for arg in "$@"; do
  case "$arg" in
    --yes|-y) DO=1 ;;
    --plan|-n) DO=0 ;;
    --jobs-only) JOBS_ONLY=1; DO=1 ;;
    -h|--help) sed -n '2,25p' "$0"; exit 0 ;;
    *) echo "unknown option: $arg (try --yes or --plan)" >&2; exit 2 ;;
  esac
done

say() { printf '%s\n' "$*"; }
act() { if [ "$DO" = 1 ]; then "$@"; fi; }

# Keep an output that the current code produced (newer than the cut-off); everything else is
# stale when SINCE is set. With no SINCE, everything present at restart time is stale.
is_stale() {
  [ -z "$SINCE" ] && return 0
  [ -z "$(find "$1" -maxdepth 0 -newermt "$SINCE" 2>/dev/null || true)" ]
}

say "== ampliconflow batch reset =="
say "runs:     $RUNS_ROOT"
say "releases: $RELEASES_ROOT"
say "locks:    $LOCKS_ROOT"
say "job name: $JOB_NAME"
say "cut-off:  ${SINCE:-<none: everything is stale>}"
[ "$DO" = 1 ] && say "mode:     acting" || say "mode:     plan only (pass --yes to act)"

# ---- 1. the old array -------------------------------------------------------
say ""
say "== 1. old jobs =="
JOBS=""
if command -v squeue >/dev/null 2>&1; then
  JOBS="$(squeue -u "$USER" -h -o '%i %j %T' 2>/dev/null | awk -v name="$JOB_NAME" 'index($2, name) == 1 {print $1}' || true)"
fi
if [ -z "$JOBS" ]; then
  say "no queued jobs named $JOB_NAME"
else
  # squeue prints a pending array task as "<base>_[<range>%<throttle>]", e.g.
  # 26038592_[173-771%24], and scancel rejects that form ("Invalid range: 173-771%24"), so
  # a reset could report it acted while the array survived and went on holding the user's
  # submit limit. Reduce every id to its base (everything before the first "_") and cancel
  # the unique set: scancel takes the base and cancels the whole array, which is the point.
  BASES="$(printf '%s\n' "$JOBS" | sed 's/_.*$//' | sort -u)"
  say "queued: $(printf '%s' "$BASES" | tr '\n' ' ')"
  if [ "$DO" = 1 ]; then
    # shellcheck disable=SC2086
    scancel $BASES && say "cancelled $(printf '%s\n' "$BASES" | wc -l) array(s)"
  fi
fi

if [ "$JOBS_ONLY" = 1 ]; then
  say ""
  say "== jobs only: outputs untouched =="
  exit 0
fi

# ---- 2. locks left by a dead job -------------------------------------------
say ""
say "== 2. stale locks =="
LOCKS=0
if [ -d "$LOCKS_ROOT" ] && ! command -v squeue >/dev/null 2>&1; then
  say "squeue is unavailable here, so no lock is touched (the worker clears its own)"
elif [ -d "$LOCKS_ROOT" ]; then
  for lock in "$LOCKS_ROOT"/*/; do
    [ -d "$lock" ] || continue
    owner="$(cat "$lock/owner" 2>/dev/null || true)"
    alive=""
    if [ -n "$owner" ] && command -v squeue >/dev/null 2>&1; then
      alive="$(squeue -h -j "$owner" -o '%T' 2>/dev/null | head -1 || true)"
    fi
    if [ -n "$owner" ] && [ -z "$alive" ]; then
      say "stale lock: $(basename "$lock") (owner $owner is gone)"
      act rm -rf "$lock"
      LOCKS=$((LOCKS + 1))
    elif [ -z "$owner" ] && [ -n "$(find "$lock" -maxdepth 0 -mmin +2 -print 2>/dev/null)" ]; then
      say "stale lock: $(basename "$lock") (no owner file)"
      act rm -rf "$lock"
      LOCKS=$((LOCKS + 1))
    fi
  done
fi
[ "$LOCKS" = 0 ] && say "no stale locks"

# ---- 3. old releases --------------------------------------------------------
say ""
say "== 3. old releases =="
RELEASES=0
STUDIES=""
STALE_RELEASES="$RELEASES_ROOT/_stale-$STAMP"
if [ -d "$RELEASES_ROOT" ]; then
  for release in "$RELEASES_ROOT"/*/; do
    [ -d "$release" ] || continue
    name="$(basename "$release")"
    case "$name" in _stale-*) continue ;; esac
    [ -f "$release/manifest.json" ] || continue
    is_stale "$release" || { say "keep (current): $name"; continue; }
    say "quarantine release: $name"
    if [ "$DO" = 1 ]; then
      mkdir -p "$STALE_RELEASES"
      if [ "$STALE_KEEP" = "1" ]; then mv "$release" "$STALE_RELEASES/"; else rm -rf "$release"; fi
    fi
    RELEASES=$((RELEASES + 1))
    STUDY="${name%%-*}"
    case " $STUDIES " in *" $STUDY "*) ;; *) STUDIES="$STUDIES $STUDY" ;; esac
  done
fi
[ "$RELEASES" = 0 ] && say "no stale releases"

# ---- 4. derived artifacts inside the run directories ------------------------
say ""
say "== 4. cached qc/feature artifacts =="
CLEANED=0
STALE_RUNS="$RUNS_ROOT/_stale-$STAMP"
if [ -d "$RUNS_ROOT" ]; then
  for rundir in "$RUNS_ROOT"/*/; do
    [ -d "$rundir" ] || continue
    name="$(basename "$rundir")"
    case "$name" in _stale-*) continue ;; esac
    is_stale "$rundir" || { continue; }
    moved=""
    for item in "${DERIVED[@]}"; do
      [ -e "$rundir/$item" ] || continue
      moved="$moved $item"
      if [ "$DO" = 1 ]; then
        mkdir -p "$STALE_RUNS/$name"
        if [ "$STALE_KEEP" = "1" ]; then mv "$rundir/$item" "$STALE_RUNS/$name/"; else rm -rf "$rundir/$item"; fi
      fi
    done
    [ -z "$moved" ] && continue
    say "cached artifacts of $name:$moved"
    CLEANED=$((CLEANED + 1))
    case " $STUDIES " in *" $name "*) ;; *) STUDIES="$STUDIES $name" ;; esac
  done
fi
[ "$CLEANED" = 0 ] && say "nothing cached to clear"

# ---- 5. what happens next ---------------------------------------------------
say ""
say "== 5. next =="
if [ -z "$(echo "$STUDIES" | tr -d ' ')" ]; then
  say "nothing to redo: no stale release and no cached artifact was found"
else
  say "these studies will be processed again on the next run:"
  for study in $STUDIES; do say "  $study"; done
  say "their reads stay on disk, so the rerun starts from the download, not from ENA"
fi
[ "$DO" = 1 ] || say "(plan only: nothing was changed)"
