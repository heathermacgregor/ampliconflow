#!/bin/bash
# Which projects are done on Lawrencium, and which have not run yet.
#
#   bash tools/lawrencium-projects.sh              # done vs yet-to-run, with the assigned subfragment
#   SHOW_DONE=0 bash tools/lawrencium-projects.sh  # hide the per-study done lines
#   SHOW_TODO=0 bash tools/lawrencium-projects.sh  # hide the per-study yet-to-run lines
#
# Read-only: it starts nothing and cancels nothing.
#
# "Done" means a release was published (a manifest.json under RELEASES_ROOT). The subfragment
# is the region that release assigned, read from its summary.json (top-level `region`, else the
# method-cohort labels; cohorts are regions). "Yet to run" means a study in the study list with
# no release, no run directory and no lock. Anything between those two shows as running/started.
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
BATCH_DIR="${BATCH_DIR:-$WORK/batch}"
RUNS_ROOT="${RUNS_ROOT:-/global/scratch/users/$USER/ampliconflow-runs}"
RELEASES_ROOT="${RELEASES_ROOT:-/global/scratch/users/$USER/ampliconflow-releases}"
LOCKS="${LOCKS:-$BATCH_DIR/locks}"
SHOW_DONE="${SHOW_DONE:-1}"
SHOW_TODO="${SHOW_TODO:-1}"
LIST_LIMIT="${LIST_LIMIT:-0}"   # 0 = print every yet-to-run study
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# The study list the batch was emitted from, else the two shipped lists.
STUDIES="${STUDIES:-}"
if [ -z "$STUDIES" ]; then
  for candidate in "$BATCH_DIR/studies.txt" "$HERE/release_01.txt" "$HERE/studies_post_microbeatlas.txt"; do
    [ -f "$candidate" ] && { STUDIES="$candidate"; break; }
  done
fi

say() { printf '%s\n' "$*"; }

# --- one line per release: study, region, samples, features, reads, created -----------------
# Reads summary.json (the light file); never reads the parquet tables. Falls back to the
# manifest for counts when summary.json is missing.
release_line() { # <release_dir> <study>
  local dir="$1" study="$2" summary="$1/summary.json" manifest="$1/manifest.json"
  python3 - "$summary" "$manifest" "$study" <<'PY' 2>/dev/null || printf '%s\t-\t-\t-\t-\t-\n' "$study"
import json, sys
summary_path, manifest_path, study = sys.argv[1], sys.argv[2], sys.argv[3]

def load(p):
    try:
        with open(p) as fh:
            return json.load(fh)
    except Exception:
        return {}

s, m = load(summary_path), load(manifest_path)
region = s.get("region")
if not region:
    groups = (s.get("cohorts") or {}).get("groups") or []
    labels = [g.get("label") for g in groups if isinstance(g, dict) and g.get("label")]
    region = ", ".join(labels) if labels else "-"
c = s.get("counts") or m.get("counts") or {}
created = s.get("created_at") or m.get("created_at") or "-"
print("%s\t%s\t%s\t%s\t%s\t%s" % (
    study, region, c.get("samples", "-"), c.get("features", "-"), c.get("reads", "-"), created))
PY
}

say "== roots =="
say "   study list : ${STUDIES:-<none found>}"
say "   runs       : $RUNS_ROOT"
say "   releases   : $RELEASES_ROOT"
say "   locks      : $LOCKS"
if [ -z "$STUDIES" ] || [ ! -f "$STUDIES" ]; then
  say ""
  say "no study list found; pass STUDIES=/path/to/studies.txt"
  exit 0
fi

# --- gather what exists ---------------------------------------------------------------------
# newest release per study, keyed by the release's own study_accession (dir names are
# <study>-<date>, but the manifest is authoritative).
declare -A released_dir released_region released_counts released_at released_when
if [ -d "$RELEASES_ROOT" ]; then
  while IFS= read -r dir; do
    [ -f "$dir/manifest.json" ] || continue
    acc="$(python3 -c 'import json,sys;print(json.load(open(sys.argv[1])).get("study_accession",""))' "$dir/manifest.json" 2>/dev/null || true)"
    [ -n "$acc" ] || continue
    mtime="$(stat -c %Y "$dir" 2>/dev/null || echo 0)"
    prev="${released_when[$acc]:-0}"
    if [ "$mtime" -ge "$prev" ]; then
      released_when["$acc"]="$mtime"
      released_dir["$acc"]="$dir"
    fi
  done < <(find "$RELEASES_ROOT" -mindepth 1 -maxdepth 1 -type d ! -name '_stale-*' 2>/dev/null)
fi

declare -A running started
if [ -d "$LOCKS" ]; then
  while IFS= read -r lock; do running["$(basename "$lock")"]=1; done < <(find "$LOCKS" -mindepth 1 -maxdepth 1 -type d 2>/dev/null)
fi
if [ -d "$RUNS_ROOT" ]; then
  while IFS= read -r rundir; do
    base="$(basename "$rundir")"
    case "$base" in _stale-*|.tmp) continue ;; esac
    [ -z "${released_dir[$base]:-}" ] && started["$base"]=1
  done < <(find "$RUNS_ROOT" -mindepth 1 -maxdepth 1 -type d 2>/dev/null)
fi

# --- classify the list ----------------------------------------------------------------------
done_lines=(); run_lines=(); todo_lines=()
ndone=0; nrun=0; ntodo=0
while IFS= read -r study; do
  study="$(printf '%s' "$study" | tr -d '[:space:]')"
  [ -n "$study" ] || continue
  case "$study" in '#'*) continue ;; esac
  if [ -n "${released_dir[$study]:-}" ]; then
    ndone=$((ndone + 1))
    line="$(release_line "${released_dir[$study]}" "$study")"
    done_lines+=("   $(printf '%s' "$line" | awk -F'\t' '{printf "%-18s %-14s | %7s | %8s | %9s | %s", $1, $2, $3, $4, $5, $6}')")
  elif [ -n "${running[$study]:-}" ] || [ -n "${started[$study]:-}" ]; then
    nrun=$((nrun + 1))
    state="started"; [ -n "${running[$study]:-}" ] && state="running (lock held)"
    run_lines+=("$(printf '   %-18s %s' "$study" "$state")")
  else
    ntodo=$((ntodo + 1))
    todo_lines+=("   $study")
  fi
done < "$STUDIES"

nlist=$((ndone + nrun + ntodo))

say ""
say "== summary (list: $(basename "$STUDIES"), $nlist studies) =="
say "   done (released) : $ndone"
say "   in progress     : $nrun"
say "   yet to run      : $ntodo"

# releases whose study is not in the list (processed from another list)
extra=0
for acc in "${!released_dir[@]}"; do
  if ! grep -qxF "$acc" "$STUDIES" 2>/dev/null; then
    [ -f "${released_dir[$acc]}/manifest.json" ] && extra=$((extra + 1)) || true
  fi
done
say "   released but not in this list: $extra"

if [ "$SHOW_DONE" = 1 ] && [ "$ndone" -gt 0 ]; then
  say ""
  say "== done (release published; subfragment = assigned region) =="
  say "   study              subfragment | samples | features | reads | released"
  for line in "${done_lines[@]}"; do say "$line"; done
fi

if [ "$nrun" -gt 0 ]; then
  say ""
  say "== in progress (no release yet) =="
  for line in "${run_lines[@]}"; do say "$line"; done
fi

if [ "$SHOW_TODO" = 1 ] && [ "$ntodo" -gt 0 ]; then
  say ""
  say "== yet to run ($ntodo) =="
  shown=0
  for line in "${todo_lines[@]}"; do
    say "$line"
    shown=$((shown + 1))
    if [ "$LIST_LIMIT" -gt 0 ] && [ "$shown" -ge "$LIST_LIMIT" ]; then
      say "   ... and $((ntodo - shown)) more (raise LIST_LIMIT)"
      break
    fi
  done
fi

say ""
say "== accounting check =="
if [ -d "$RELEASES_ROOT" ]; then
  say "   release dirs on disk: $(find "$RELEASES_ROOT" -mindepth 1 -maxdepth 1 -type d ! -name '_stale-*' 2>/dev/null | wc -l)"
  stale="$(find "$RELEASES_ROOT" -mindepth 1 -maxdepth 1 -type d -name '_stale-*' 2>/dev/null | wc -l)"
  [ "$stale" -gt 0 ] && say "   ($stale quarantined set(s) under _stale-*)"
fi
