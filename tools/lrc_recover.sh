#!/usr/bin/env bash
# lrc_recover.sh - after `git pull`, confirm the ENA -> NCBI SRA read fallback is usable here.
#
# Background: ENA's file host (ftp.sra.ebi.ac.uk) goes unreachable for stretches, and a failed
# download used to be a hard exit for the whole run. ampliconflow now retries those runs from
# NCBI SRA (src/ampliconflow/mirrors.py, commit 0de693b). That fallback needs two things on this
# machine: the pulled commit, and fasterq-dump reachable from the job's PATH. This script checks
# both, prints the PATH line to add to the worker, and can list what failed so it can be requeued.
#
# It only inspects by default. Nothing is submitted, nothing is downloaded, unless you pass --live.
#
#   tools/lrc_recover.sh                 # checks, and prints the export line
#   tools/lrc_recover.sh --live          # also fetch one small run from NCBI to prove it works
#   tools/lrc_recover.sh --failed        # list studies whose jobs failed recently (for requeue)
#
# Exit: 0 ready, 2 the fallback is not usable here.

set -uo pipefail

REPO=${REPO:-/global/home/users/hmacgregor/amplicon/ampliconflow}
BATCH=${BATCH:-$HOME/amplicon/batch}
PY=${PY:-}
SINCE=${SINCE:-$(date -d '4 days ago' +%Y-%m-%d 2>/dev/null || date -v-4d +%Y-%m-%d)}
LIVE=0
FAILED=0

usage() { sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; }

while [ $# -gt 0 ]; do
  case "$1" in
    --repo)   REPO=$2; shift 2 ;;
    --batch)  BATCH=$2; shift 2 ;;
    --python) PY=$2; shift 2 ;;
    --since)  SINCE=$2; shift 2 ;;
    --live)   LIVE=1; shift ;;
    --failed) FAILED=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 1 ;;
  esac
done

ok=0; warn=0
say()  { printf '%s\n' "$*"; }
good() { printf '  OK    %s\n' "$*"; }
bad()  { printf '  FAIL  %s\n' "$*"; ok=2; }
note() { printf '  note  %s\n' "$*"; warn=1; }

say "ampliconflow LRC readiness  ($(date -Is))"
say "repo: $REPO"

# ── 1. the checkout carries the fallback ──────────────────────────────────────
if git -C "$REPO" rev-parse --short HEAD >/dev/null 2>&1; then
  head=$(git -C "$REPO" rev-parse --short HEAD)
  good "git HEAD $head ($(git -C "$REPO" log -1 --format=%s | cut -c1-60))"
else
  bad "not a git checkout: $REPO"
fi
if [ -f "$REPO/src/ampliconflow/mirrors.py" ]; then
  good "mirrors.py present"
else
  bad "mirrors.py missing - run 'git -C $REPO pull' (needs commit 0de693b or later)"
fi
if grep -q "fetch_run_from_ncbi" "$REPO/src/ampliconflow/download.py" 2>/dev/null; then
  good "download.py wires the fallback"
else
  bad "download.py has no fallback call - the pull did not land"
fi

# ── 2. an interpreter that can import it ──────────────────────────────────────
if [ -z "$PY" ]; then
  for c in "$REPO/.venv/bin/python" "$(command -v ampflow 2>/dev/null)" \
           "$HOME/miniconda3/envs/ampliconflow/bin/python" \
           /global/home/users/$USER/miniconda3/envs/ampliconflow/bin/python \
           "$(command -v python3 2>/dev/null)"; do
    [ -n "$c" ] && [ -x "$c" ] && { PY=$c; break; }
  done
fi
if [ -n "$PY" ] && PYTHONPATH="$REPO/src" "$PY" -c "import ampliconflow.mirrors" >/dev/null 2>&1; then
  good "fallback imports under $PY"
else
  bad "cannot import ampliconflow.mirrors (set --python / -- PYTHONPATH=$REPO/src)"
fi

# ── 3. fasterq-dump reachable ─────────────────────────────────────────────────
FQ=""
for c in "$(command -v fasterq-dump 2>/dev/null)" \
         "$HOME/sratoolkit/bin/fasterq-dump" \
         "$HOME/miniconda3/envs/metagenomics_env/bin/fasterq-dump" \
         /global/home/users/$USER/miniconda3/envs/metagenomics_env/bin/fasterq-dump; do
  [ -n "$c" ] && [ -x "$c" ] && { FQ=$c; break; }
done
if [ -z "$FQ" ] && command -v module >/dev/null 2>&1; then
  for m in sratoolkit sra-tools; do
    if module load "$m" >/dev/null 2>&1; then
      c=$(command -v fasterq-dump 2>/dev/null)
      [ -n "$c" ] && { FQ=$c; note "found after 'module load $m' (add that to the worker)"; break; }
    fi
  done
fi
if [ -z "$FQ" ]; then
  FQ=$(find "$HOME" -maxdepth 6 -name fasterq-dump -type f -perm -u+x 2>/dev/null | head -1)
  [ -n "$FQ" ] && note "found by search; make it explicit in the worker"
fi
if [ -n "$FQ" ]; then
  v=$("$FQ" --version 2>&1 | head -1)
  good "fasterq-dump: $FQ  ($v)"
  say ""
  say "  add this line to the worker script before it runs ampflow:"
  say "      export PATH=\"$(dirname "$FQ"):\$PATH\""
  say ""
else
  bad "fasterq-dump not found - the fallback will refuse ('not found; cannot expand .sra')"
  note "install sratoolkit: curl -O https://ftp.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-ubuntu64.tar.gz, untar to ~/sratoolkit, or mamba install -c bioconda sratoolkit"
fi

# ── 4. optional live proof ────────────────────────────────────────────────────
if [ "$LIVE" = 1 ]; then
  if [ -n "$PY" ] && [ -n "$FQ" ]; then
    tmp=$("$PY" - "$REPO" "$FQ" <<'PY'
import pathlib, sys, tempfile
repo, fq = sys.argv[1], sys.argv[2]
sys.path.insert(0, str(pathlib.Path(repo) / "src"))
from ampliconflow.mirrors import fetch_run_from_ncbi
out = pathlib.Path(tempfile.mkdtemp(prefix="lrc_recover_"))
rec = fetch_run_from_ncbi("SRR19358281", out, fasterq_dump=fq)
print(("ok" if rec.get("ok") else "FAILED") + " | " + str(rec.get("error") or
      [pathlib.Path(f["path"]).name for f in rec.get("files", [])]))
PY
)
    case "$tmp" in
      ok*) good "live NCBI fetch: $tmp" ;;
      *)   bad "live NCBI fetch: $tmp" ;;
    esac
  else
    note "--live skipped (need both an interpreter and fasterq-dump)"
  fi
fi

# ── 5. what failed (for requeue) ──────────────────────────────────────────────
if [ "$FAILED" = 1 ]; then
  say ""
  say "jobs FAILED since $SINCE (name / id):"
  sacct -u "$USER" -X --starttime="$SINCE" --format=JobID%18,JobName%26,State,End -n 2>/dev/null \
    | awk '$3 ~ /FAILED|TIMEOUT|OUT_OF_MEM/ {print "  "$1"  "$2"  "$3}' | head -25
  say ""
  say "requeue with the batch drivers, e.g.:"
  say "  bash $BATCH/small/submit.sh      # and $BATCH/large/submit.sh"
  say "  (studies already finished are skipped by the driver's own state check)"
fi

say ""
if [ "$ok" = 2 ]; then say "NOT READY - fix the FAIL lines above"; else say "READY"; fi
exit "$ok"
