#!/bin/bash
# The release ledger on Lawrencium: what is published, what is quarantined, what is missing.
#
#   bash tools/lawrencium-releases.sh                                # the report
#   bash tools/lawrencium-releases.sh --json                         # machine readable
#   bash tools/lawrencium-releases.sh --restore-quarantine           # dry run
#   bash tools/lawrencium-releases.sh --restore-quarantine --apply   # move the newest copy back
#   bash tools/lawrencium-releases.sh --prune-quarantine --apply     # delete superseded copies
#
# Read-only unless --apply is given. Roots come from <batch>/roots.env (what lawrencium-go.sh
# records), else RELEASES_ROOT/BATCH_DIR, else the scratch layout, the same resolution
# lawrencium-status.sh uses.
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
BATCH_DIR="${BATCH_DIR:-$WORK/batch}"
ROOTS_FILE="${ROOTS_FILE:-$BATCH_DIR/roots.env}"
ENV_RELEASES="${RELEASES_ROOT:-}"
if [ -f "$ROOTS_FILE" ]; then
  # shellcheck disable=SC1090
  . "$ROOTS_FILE"
fi
[ -n "$ENV_RELEASES" ] && RELEASES_ROOT="$ENV_RELEASES"

SCRATCH_BASES=()
for base in "${SCRATCH:-}" "/global/scratch/users/$USER" "/global/scratch2/users/$USER" \
            "/global/scratch/$USER" "/scratch/$USER"; do
  [ -n "$base" ] && [ -d "$base" ] && SCRATCH_BASES+=("$base")
done

resolve_root() { # <name> <explicit value>
  local name="$1" value="${2:-}" base candidate
  local candidates=()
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

RELEASES_ROOT="${RELEASES_ROOT:-$(resolve_root releases "")}"
exec python3 "$(dirname "$(realpath "$0")")/release_status.py" \
  --releases "$RELEASES_ROOT" --batch "$BATCH_DIR" "$@"
