#!/bin/bash
# Which projects are done on Lawrencium, which are running, and which have not started.
#
#   bash tools/lawrencium-projects.sh              # done vs running vs yet-to-run
#   SHOW_DONE=0 bash tools/lawrencium-projects.sh  # hide the per-study done lines
#   SHOW_TODO=0 bash tools/lawrencium-projects.sh  # hide the per-study yet-to-run lines
#   LIST_LIMIT=10 bash tools/lawrencium-projects.sh
#   RUNS_ROOT=... RELEASES_ROOT=... bash tools/lawrencium-projects.sh
#
# Read-only: it starts nothing and cancels nothing.
#
# "Done" means a published release: the release directory holds manifest.json, which `publish`
# writes LAST, beside checksums.txt. A release directory WITHOUT that manifest is a study in
# flight: `publish` creates the directory, fills it with the tables, sequences and tree, and
# only then writes the manifest. Counting only the complete releases is what made this tool
# report "3 done" while the releases root held two dozen directories, so every directory on
# disk is classified now (released / staging / empty) and the accounting section reconciles
# the counts with the directory listing a person can see for themselves.
#
# The subfragment is the region the release assigned, read from its summary.json (top-level
# `region`, else the method-cohort labels; cohorts are regions).
#
# A directory with the tables and the sequences but no manifest looks identical whether the
# task was refused by the release gate, crashed or was cancelled, so the report also reads the
# task logs and counts what actually happened: published, refused (with the failing check),
# crashed, skipped, unfinished. SHOW_LOGS=0 hides that section. A task killed by Slurm leaves
# no trace at all, so the report also reads sacct for the array's task states (SHOW_JOBS=0
# hides that) and counts what a restart quarantined under _stale-*/.
set -euo pipefail

WORK="${WORK:-$HOME/amplicon}"
BATCH_DIR="${BATCH_DIR:-$WORK/batch}"
SHOW_DONE="${SHOW_DONE:-1}"
SHOW_TODO="${SHOW_TODO:-1}"
LIST_LIMIT="${LIST_LIMIT:-0}"   # 0 = print every yet-to-run study
SHOW_LOGS="${SHOW_LOGS:-1}"     # 0 = hide the task-log outcome section
SHOW_JOBS="${SHOW_JOBS:-1}"     # 0 = hide the sacct job-state section
JOB_NAME="${JOB_NAME:-ampflow-batch}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Where the batch actually writes. lawrencium-go.sh keeps runs and releases OFF the quota'd
# $HOME (its step 4: scratch only) and records the paths it chose in $BATCH_DIR/roots.env. Read
# that first. Only if it is absent does this guess, and it guesses scratch before $WORK,
# because $WORK/runs is what a pre-move run left behind: reading it reported "done: 0" while
# the live releases sat on scratch. An explicit env var always wins.
ROOTS_FILE="${ROOTS_FILE:-$BATCH_DIR/roots.env}"
ENV_RUNS_ROOT="${RUNS_ROOT:-}"
ENV_RELEASES_ROOT="${RELEASES_ROOT:-}"
if [ -f "$ROOTS_FILE" ]; then
  # shellcheck disable=SC1090
  . "$ROOTS_FILE"
  ROOTS_SOURCE="$ROOTS_FILE"
else
  ROOTS_SOURCE="(no $ROOTS_FILE; discovered)"
fi
[ -n "$ENV_RUNS_ROOT" ] && RUNS_ROOT="$ENV_RUNS_ROOT"
[ -n "$ENV_RELEASES_ROOT" ] && RELEASES_ROOT="$ENV_RELEASES_ROOT"

SCRATCH_BASES=()
for base in "${SCRATCH:-}" "/global/scratch/users/$USER" "/global/scratch2/users/$USER" \
            "/global/scratch/$USER" "/scratch/$USER"; do
  [ -n "$base" ] && [ -d "$base" ] && SCRATCH_BASES+=("$base")
done

resolve_root() { # <name> <env value>
  local name="$1" value="${2:-}"
  [ -n "$value" ] && { printf '%s' "$value"; return; }
  local candidates=() base candidate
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
LOCKS="${LOCKS:-$BATCH_DIR/locks}"
LOGS_DIR="${LOGS_DIR:-$BATCH_DIR/logs}"

# The batch's own lists, in the order it writes them. lawrencium-go.sh splits the sorted list
# into studies-small.txt and studies-large.txt and emits one array per half, so the report has
# to read BOTH halves: reading only studies.txt, which the split leaves behind, made studies
# that were already released fall outside the list the report compared against, and the
# summary said "done: 0" while the releases sat on disk. An explicit STUDIES still wins, and
# ":" separates several lists.
LIST_SEP=":"
LISTS="${STUDIES:-}"
if [ -z "$LISTS" ]; then
  # One family of lists, never both: the split lists the launcher writes, and only if they are
  # absent the copies batch emit leaves in each array's output directory. Reading both printed
  # the same file twice under one name.
  split=()
  for candidate in "$BATCH_DIR/studies-small.txt" "$BATCH_DIR/studies-large.txt"; do
    [ -s "$candidate" ] && split+=("$candidate")
  done
  if [ "${#split[@]}" -eq 0 ]; then
    for candidate in "$BATCH_DIR/small/studies.txt" "$BATCH_DIR/large/studies.txt"; do
      [ -s "$candidate" ] && split+=("$candidate")
    done
  fi
  if [ "${#split[@]}" -gt 0 ]; then
    for candidate in "${split[@]}"; do LISTS="${LISTS:+$LISTS$LIST_SEP}$candidate"; done
  else
    for candidate in "$BATCH_DIR/studies.txt" "$HERE/release_01.txt" "$HERE/studies_post_microbeatlas.txt"; do
      [ -f "$candidate" ] && { LISTS="$candidate"; break; }
    done
  fi
fi

python3 - "$LISTS" "$RUNS_ROOT" "$RELEASES_ROOT" "$LOCKS" "$SHOW_DONE" "$SHOW_TODO" "$LIST_LIMIT" "$ROOTS_SOURCE" "$LOGS_DIR" "$SHOW_LOGS" "$JOB_NAME" "$SHOW_JOBS" <<'PY'
import json
import os
import re
import sys
import time
from pathlib import Path

(lists_arg, runs_root, releases_root, locks_dir, show_done, show_todo, list_limit,
 roots_source, logs_dir, show_logs, job_name, show_jobs) = sys.argv[1:13]
show_done, show_todo, list_limit = show_done == "1", show_todo == "1", int(list_limit)
show_logs = show_logs == "1"
show_jobs = show_jobs == "1"
list_paths = [part for part in lists_arg.split(os.pathsep) if part]

DATE_SUFFIX = re.compile(r"-\d{8}$")
CONTRACT_FILES = ("manifest.json", "summary.json", "checksums.txt")
CONTRACT_DIRS = ("studies", "samples", "runs", "features", "tables", "sequences", "tree")


def study_of(name: str) -> str:
    """The study in a release dir name `<study>-<YYYYMMDD>`."""
    return DATE_SUFFIX.sub("", name)


def load(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}


def mtime(path: Path) -> float:
    try:
        return path.stat().st_mtime
    except OSError:
        return 0.0


def age(seconds: float) -> str:
    minutes = int(max(0.0, time.time() - seconds) // 60)
    hours, minutes = divmod(minutes, 60)
    return f"{hours}h{minutes:02d}m" if hours else f"{minutes}m"


def entries(path: Path) -> list[str]:
    try:
        return sorted(p.name for p in path.iterdir())
    except OSError:
        return []


def release_facts(directory: Path) -> dict:
    """Everything the report wants about one release directory."""
    names = entries(directory)
    manifest = load(directory / "manifest.json") if "manifest.json" in names else {}
    summary = load(directory / "summary.json") if "summary.json" in names else {}
    refusal = load(directory / "refused.json") if "refused.json" in names else {}
    if "manifest.json" in names:
        state = "released"
    elif refusal:
        state = "refused"
    elif names:
        state = "staging"
    else:
        state = "empty"
    region = summary.get("region")
    if not region:
        groups = (summary.get("cohorts") or {}).get("groups") or []
        labels = [g.get("label") for g in groups if isinstance(g, dict) and g.get("label")]
        region = ", ".join(labels) if labels else "-"
    counts = summary.get("counts") or manifest.get("counts") or {}
    created = summary.get("created_at") or manifest.get("created_at") or "-"
    study = manifest.get("study_accession") or summary.get("study_accession") or study_of(directory.name)
    artifacts = [n for n in CONTRACT_FILES if n in names] + [n for n in CONTRACT_DIRS if n in names]
    return {
        "dir": directory,
        "state": state,
        "study": study,
        "region": region,
        "samples": counts.get("samples", "-"),
        "features": counts.get("features", "-"),
        "reads": counts.get("reads", "-"),
        "created": created,
        "mtime": mtime(directory),
        "artifacts": artifacts,
        "refusals": [item.get("check", "?") for item in (refusal.get("failed") or [])],
        "refused_at": refusal.get("refused_at"),
    }


# --- the releases root: every directory, classified ------------------------------------------
best: dict[str, dict] = {}
release_dirs = 0
quarantined = 0
released_dirs = 0
staging_dirs = 0
empty_dirs = 0
if Path(releases_root).is_dir():
    for directory in sorted(p for p in Path(releases_root).iterdir() if p.is_dir()):
        if directory.name.startswith("_stale-"):
            quarantined += 1
            continue
        release_dirs += 1
        facts = release_facts(directory)
        released_dirs += facts["state"] == "released"
        staging_dirs += facts["state"] == "staging"
        empty_dirs += facts["state"] == "empty"
        prev = best.get(facts["study"])
        rank = {"released": 3, "refused": 2, "staging": 1, "empty": 0}
        if prev is None or (rank[facts["state"]], facts["mtime"]) > (rank[prev["state"]], prev["mtime"]):
            best[facts["study"]] = facts

# --- runs and locks: what has started -------------------------------------------------------
started: set[str] = set()
if Path(runs_root).is_dir():
    for directory in Path(runs_root).iterdir():
        if directory.is_dir() and not directory.name.startswith("_stale-") and directory.name != ".tmp":
            started.add(directory.name)
running: set[str] = set()
if Path(locks_dir).is_dir():
    for directory in Path(locks_dir).iterdir():
        if directory.is_dir():
            running.add(directory.name)

# --- roots first, so the reader sees which paths were actually read -------------------------
print("== roots ==")
print(f"   roots from : {roots_source}")
print(f"   study lists: {', '.join(list_paths) if list_paths else '<none found>'}")
print(f"   runs       : {runs_root}{'' if Path(runs_root).is_dir() else ' (missing)'}")
print(f"   releases   : {releases_root}{'' if Path(releases_root).is_dir() else ' (missing)'}")
print(f"   locks      : {locks_dir}{'' if Path(locks_dir).is_dir() else ' (missing)'}")

readable = [path for path in list_paths if Path(path).is_file()]
if not readable:
    print()
    print("no study list found; pass STUDIES=/path/to/studies.txt")
    raise SystemExit(0)

studies = []
seen: set[str] = set()
counts = []
for path in readable:
    found = 0
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        accession = line.split("#", 1)[0].strip()
        if not accession:
            continue
        found += 1
        if accession not in seen:
            seen.add(accession)
            studies.append(accession)
    counts.append((Path(path).name, found))

def _age_suffix(facts):
    return f"; release dir {age(facts['mtime'])} old" if facts else ""


done, in_progress, todo = [], [], []
for study in studies:
    facts = best.get(study)
    if facts and facts["state"] == "released":
        done.append((study, facts))
    elif study in running:
        in_progress.append((study, f"running (lock held){_age_suffix(facts)}", facts))
    elif facts and facts["state"] == "refused":
        reasons = ", ".join(facts["refusals"][:3]) or "see refused.json"
        in_progress.append(
            (study, f"refused by the release gate ({reasons}); {age(facts['mtime'])} old", facts)
        )
    elif facts:
        shown = ",".join(facts["artifacts"][:4]) or "empty dir"
        in_progress.append(
            (study, f"{facts['state']} (no manifest.json; {age(facts['mtime'])} old; {shown})", facts)
        )
    elif study in started:
        in_progress.append((study, "started (run dir; no release yet)", None))
    else:
        todo.append(study)


study_set = set(studies)
released_off_list = sorted(s for s, f in best.items() if f["state"] == "released" and s not in study_set)
other_off_list = sorted(s for s, f in best.items() if f["state"] != "released" and s not in study_set)
label = " + ".join(f"{name} ({count})" for name, count in counts)

print()
print(f"== summary (lists: {label}, {len(studies)} studies) ==")
print(f"   done (released) : {len(done)}")
print(f"   in progress     : {len(in_progress)}")
print(f"   yet to run      : {len(todo)}")
refused_n = sum(1 for _s, f in done if False) + sum(
    1 for _s, _state, f in in_progress if f and f["state"] == "refused")
if refused_n:
    print(f"   refused by the gate: {refused_n} (recorded, not retried unless the refused.json is removed)")
if released_off_list:
    print(f"   released but not in these lists: {len(released_off_list)}")
if other_off_list:
    print(f"   release dirs not in these lists : {len(other_off_list)} (no manifest yet)")

if show_done and done:
    print()
    print("== done (release published; subfragment = assigned region) ==")
    print("   study              subfragment | samples | features | reads | released")
    for study, facts in done:
        print("   %-18s %-14s | %7s | %8s | %9s | %s" % (
            study, facts["region"], facts["samples"], facts["features"], facts["reads"], facts["created"]))

if in_progress:
    print()
    print("== in progress (no complete release yet) ==")
    for study, state, _facts in in_progress:
        print("   %-18s %s" % (study, state))

if show_todo and todo:
    print()
    print(f"== yet to run ({len(todo)}) ==")
    shown = 0
    for study in todo:
        print(f"   {study}")
        shown += 1
        if list_limit > 0 and shown >= list_limit:
            print(f"   ... and {len(todo) - shown} more (raise LIST_LIMIT)")
            break

if released_off_list:
    print()
    print("== released, not in these lists (processed from another list) ==")
    print("   study              subfragment | samples | features | reads | released")
    for study in released_off_list[:20]:
        facts = best[study]
        print("   %-18s %-14s | %7s | %8s | %9s | %s" % (
            study, facts["region"], facts["samples"], facts["features"], facts["reads"], facts["created"]))
    if len(released_off_list) > 20:
        print(f"   ... and {len(released_off_list) - 20} more")
if other_off_list:
    print()
    print("== release dirs, not in these lists (no manifest yet) ==")
    for study in other_off_list[:20]:
        facts = best[study]
        print("   %-18s %s (%s)" % (study, facts["state"], facts["dir"].name))
    if len(other_off_list) > 20:
        print(f"   ... and {len(other_off_list) - 20} more")

print()
print("== accounting check ==")
if Path(releases_root).is_dir():
    print(f"   release dirs on disk : {release_dirs} "
          f"({released_dirs} released, {staging_dirs} staging, {empty_dirs} empty)")
    if quarantined:
        print(f"   quarantined          : {quarantined} under _stale-*")
if Path(runs_root).is_dir():
    print(f"   run dirs on disk     : {len(started)}")
print(f"   locks held           : {len(running)}")
print(f"   studies in the list  : {len(studies)}")

# What the quarantine holds. A reset moves whole release directories under _stale-<stamp>/, so
# the studies a relaunch cancelled are still on disk and still countable: without this, a
# release that a restart quarantined reads as work that never happened.
held = held_released = 0
if Path(releases_root).is_dir():
    for stamp in Path(releases_root).glob("_stale-*"):
        if not stamp.is_dir():
            continue
        for child in stamp.iterdir():
            if child.is_dir():
                held += 1
                held_released += (child / "manifest.json").is_file()
if held:
    print(f"   inside _stale-*      : {held} release dirs ({held_released} published)")

# How the array's own tasks ended. A killed task (Slurm walltime, scancel, OOM) leaves no
# traceback and no refusal in its log, so the log section cannot see it; sacct can, and it says
# which of the two it was.
if show_jobs:
    import shutil
    import subprocess

    if shutil.which("sacct"):
        since = time.strftime("%Y-%m-%dT%H:%M", time.localtime(time.time() - 4 * 86400))
        try:
            done = subprocess.run(
                ["sacct", "-X", "-n", "-S", since, "--name",
                 f"{job_name}-small,{job_name}-large", "--format=State%20"],
                capture_output=True, text=True, timeout=90,
            ).stdout
        except Exception:
            done = ""
        states: dict[str, int] = {}
        for line in done.splitlines():
            state = line.strip().split()[0] if line.strip() else ""
            if state:
                states[state] = states.get(state, 0) + 1
        if states:
            top = sorted(states.items(), key=lambda item: -item[1])
            print()
            print(f"== job states (sacct --name {job_name}-small,{job_name}-large, 4 days) ==")
            print("   " + ", ".join(f"{state} {count}" for state, count in top))

# --- why the in-flight studies are where they are --------------------------------------------
# A directory holding the tables and the sequences with no manifest looks the same whether the
# task was refused by the release gate, crashed, or was cancelled mid-publish, and the report
# cannot tell them apart. The task log can: the worker writes its timeline there, with the
# study in every line. Read the tail of each log (the end state is at the end) and count what
# happened, so "why so few releases" is answered here instead of by hand at a shell prompt.
LOG_TAIL_BYTES = 500_000
LOG_FILES = 600


def tail_text(path: Path) -> str:
    try:
        with open(path, "rb") as handle:
            handle.seek(0, os.SEEK_END)
            size = handle.tell()
            handle.seek(max(0, size - LOG_TAIL_BYTES))
            return handle.read().decode("utf-8", "replace")
    except OSError:
        return ""


logs = Path(logs_dir)
if logs.is_dir():
    files = sorted((f for f in logs.glob("*.out") if f.is_file()),
                   key=mtime, reverse=True)[:LOG_FILES]
    published = refused = crashed = skipped = unfinished = 0
    reasons: dict[str, int] = {}
    for path in files:
        text = tail_text(path)
        if "already released; skip" in text or "refused by the release gate earlier; skip" in text:
            skipped += 1
            continue
        if "published " in text:
            published += 1
            continue
        if "fails the quality gate" in text:
            refused += 1
            for line in text.splitlines():
                if "fails the quality gate" not in line:
                    continue
                detail = line.split("quality gate:", 1)[-1]
                for item in detail.split(";"):
                    name = item.strip().split("(")[0].strip()
                    if name:
                        reasons[name] = reasons.get(name, 0) + 1
            continue
        if "Traceback (most recent call last)" in text or "Error:" in text:
            crashed += 1
            continue
        unfinished += 1
    if show_logs:
        print()
        print(f"== task logs ({logs_dir}) ==")
        print(f"   logs read        : {len(files)}"
              + (f" (newest: {files[0].name})" if files else ""))
        print(f"   published        : {published}")
        print(f"   refused by gate  : {refused}")
        print(f"   crashed          : {crashed}")
        print(f"   skipped          : {skipped} (already released, or refused earlier)")
        print(f"   unfinished       : {unfinished}")
        if reasons:
            top = sorted(reasons.items(), key=lambda item: -item[1])[:5]
            print("   the gate refuses on: " + ", ".join(f"{name} ({count})" for name, count in top))
        if files:
            print(f"   newest task ({files[0].name}) ends with:")
            for line in tail_text(files[0]).splitlines()[-6:]:
                print(f"      {line}")
PY
