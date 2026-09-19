#!/usr/bin/env python3
"""The release ledger: what is published, what is quarantined, what is missing.

Counts the release root, never a log marker. A release is a directory holding `summary.json`;
one under `_stale-*` is quarantined. A study whose only copy is quarantined is STRANDED: it is
published on disk and invisible to every count, which is how seven studies went missing on
2026-09-18.

    python3 tools/release_status.py                        # the report
    python3 tools/release_status.py --json                 # machine readable
    python3 tools/release_status.py --restore-quarantine            # dry run
    python3 tools/release_status.py --restore-quarantine --apply    # move the newest copy back
    python3 tools/release_status.py --prune-quarantine --apply      # delete superseded copies

Nothing moves or is deleted without --apply. Restore runs before prune, so a keeper is never
deleted in the same pass. Roots default to the Lawrencium layout; override with --releases,
--batch, --logs, or the RUNS_ROOT/RELEASES_ROOT/BATCH_DIR environment.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

USER = os.environ.get("USER", "hmacgregor")
DEFAULT_RELEASES = f"/global/scratch/users/{USER}/ampliconflow-releases"
DEFAULT_BATCH = f"/global/home/users/{USER}/amplicon/batch"
QUARANTINE_PREFIX = "_stale-"
DATE_SUFFIX = re.compile(r"-\d{8}$")
STUDY_LISTS = {
    "ampflow-batch-small": "studies-small.txt",
    "ampflow-batch-large": "studies-large.txt",
}
GATE_REFUSAL = "gate failed for at least one run"


def accession(name: str) -> str:
    """PRJEB12113-20260917 -> PRJEB12113. A name with no date is returned unchanged."""
    return DATE_SUFFIX.sub("", name)


@dataclass
class Release:
    path: Path
    name: str
    accession: str
    quarantined: bool


@dataclass
class Ledger:
    live: dict[str, Release] = field(default_factory=dict)
    stale: dict[str, list[Release]] = field(default_factory=lambda: defaultdict(list))

    @property
    def stranded(self) -> list[str]:
        """Studies whose only copy is quarantined."""
        return sorted(a for a in self.stale if a not in self.live)

    @property
    def keepers(self) -> list[Release]:
        """The newest quarantined copy of each stranded study: these get restored."""
        return sorted(
            (sorted(self.stale[a], key=lambda r: r.name)[-1] for a in self.stranded),
            key=lambda r: str(r.path),
        )

    @property
    def prunable(self) -> list[Release]:
        """Quarantined copies of a live study, plus the older duplicates of a restored one."""
        keep = {r.path for r in self.keepers}
        superseded = [r for a in self.live for r in self.stale.get(a, [])]
        older = [r for a in self.stranded for r in self.stale[a] if r.path not in keep]
        return sorted(superseded + older, key=lambda r: str(r.path))


def scan_releases(root: Path) -> Ledger:
    """Walk the release root once. Quarantined releases live at <root>/_stale-<stamp>/<study>."""
    ledger = Ledger()
    if not root.is_dir():
        return ledger
    for summary in root.rglob("summary.json"):
        rel = summary.parent.relative_to(root)
        parts = rel.parts
        if any(part.startswith(QUARANTINE_PREFIX) for part in parts):
            name = parts[-1]
            ledger.stale[accession(name)].append(
                Release(summary.parent, name, accession(name), True)
            )
        else:
            # any depth: releases are named <STUDY>-<YYYYMMDD> at the root, but a nested
            # layout should not be invisible, and the accession dedup already collapses
            # the dated copies (Lawrencium 2026-09-18: 110 release dirs, 91 accessions)
            key = accession(rel.name)
            if key not in ledger.live:
                ledger.live[key] = Release(summary.parent, rel.name, key, False)
    return ledger


def read_studies(path: Path) -> list[str]:
    """The study accessions a batch list names, one per array task, in order."""
    if not path.is_file():
        return []
    out = []
    for line in path.read_text(errors="replace").splitlines():
        text = line.split("#", 1)[0].strip()
        if text:
            out.append(text.split()[0])
    return out


def study_lists(batch: Path, single: Path | None = None) -> dict[str, list[str]]:
    if single is not None:
        return {next(iter(STUDY_LISTS)): read_studies(single)}
    return {job: read_studies(batch / name) for job, name in STUDY_LISTS.items()}


def job_states(days: int = 6) -> list[tuple[str, str, str]]:
    """(job name, job id, state) for both arrays, `-X` so job steps are not counted as jobs."""
    rows: list[tuple[str, str, str]] = []
    for job in STUDY_LISTS:
        cmd = [
            "sacct",
            "--name",
            job,
            "--starttime",
            f"now-{days}days",
            "-X",
            "--format",
            "JobID%24,State",
            "--parsable",
        ]
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, check=False).stdout
        except OSError:
            continue
        for line in out.splitlines()[1:]:
            parts = line.split("|")
            if len(parts) >= 2 and parts[0]:
                rows.append((job, parts[0], parts[1]))
    return rows


def log_tail(logs: Path, jobid: str, lines: int = 5) -> str:
    path = logs / f"{jobid.split('.')[0]}.out"
    if not path.is_file():
        return ""
    try:
        with path.open(errors="replace") as handle:
            return "".join(handle.readlines()[-lines:])
    except OSError:
        return ""


def classify_failures(rows, lists, live, logs: Path) -> dict:
    """A gate refusal is not a crash, and only the task's own tail tells them apart."""
    refused = crashed = 0
    studies: set[str] = set()
    for job, jobid, state in rows:
        if state != "FAILED":
            continue
        match = re.search(r"_(\d+)$", jobid)
        study = None
        if match is not None:
            ordered = lists.get(job, [])
            index = int(match.group(1))
            if index < len(ordered):
                study = ordered[index]
        if study:
            studies.add(study)
        if GATE_REFUSAL in log_tail(logs, jobid):
            refused += 1
        else:
            crashed += 1
    return {
        "failed_jobs": refused + crashed,
        "gate_refused": refused,
        "crashed": crashed,
        "failed_studies": sorted(studies),
        "failed_without_release": sorted(s for s in studies if s not in live),
    }


def report(ledger: Ledger, studies: list[str], jobs: dict, show: int = 20) -> None:
    outstanding = [s for s in studies if s not in ledger.live]
    print(f"studies listed      : {len(studies)}")
    print(f"released (live)     : {len(ledger.live)}")
    print(f"outstanding         : {len(outstanding)}")
    print(f"quarantined studies : {len(ledger.stale)}")
    print(f"stranded (no live)  : {len(ledger.stranded)}")
    for a in ledger.stranded:
        newest = sorted(ledger.stale[a], key=lambda r: r.name)[-1]
        print(f"  STRANDED {a:20s} {newest.path}")
    if jobs:
        print(f"failed jobs         : {jobs['failed_jobs']}")
        print(f"  gate-refused      : {jobs['gate_refused']}   (the gate working, not a crash)")
        print(f"  crashed           : {jobs['crashed']}")
        print(f"  failed studies    : {len(jobs['failed_studies'])}")
        print(f"  failed, no release: {len(jobs['failed_without_release'])}")
        for s in jobs["failed_without_release"][:show]:
            print(f"    {s}")
    if ledger.keepers:
        print(f"\n--restore-quarantine: {len(ledger.keepers)} to move back")
        for r in ledger.keepers:
            print(f"    {r.path}")
    if ledger.prunable:
        print(f"\n--prune-quarantine: {len(ledger.prunable)} to delete")
        for r in ledger.prunable:
            print(f"    {r.path}")


def restore(ledger: Ledger) -> int:
    moved = 0
    for release in ledger.keepers:
        target = release.path.parent.parent / release.name
        if target.exists():
            print(f"skip, a live copy exists: {target}")
            continue
        print(f"mv {release.path} -> {target}")
        release.path.rename(target)
        moved += 1
    return moved


def prune(ledger: Ledger) -> int:
    removed = 0
    keep = {r.path for r in ledger.keepers}
    for release in ledger.prunable:
        if release.path in keep or not release.quarantined:
            continue
        # defence in depth: only ever touch a directory inside a _stale-* parent
        if not release.path.parent.name.startswith(QUARANTINE_PREFIX):
            continue
        if not release.path.is_dir():
            continue
        print(f"rm -rf {release.path}")
        for child in sorted(release.path.rglob("*"), reverse=True):
            child.unlink() if child.is_file() or child.is_symlink() else child.rmdir()
        release.path.rmdir()
        removed += 1
    return removed


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--releases", default=os.environ.get("RELEASES_ROOT", DEFAULT_RELEASES))
    parser.add_argument("--batch", default=os.environ.get("BATCH_DIR", DEFAULT_BATCH))
    parser.add_argument("--logs", default=None, help="default: <batch>/logs")
    parser.add_argument("--studies", default=None, help="a single study-list file")
    parser.add_argument("--days", type=int, default=6, help="how far back sacct looks")
    parser.add_argument("--no-jobs", action="store_true", help="skip the sacct section")
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--restore-quarantine", action="store_true")
    parser.add_argument("--prune-quarantine", action="store_true")
    parser.add_argument("--apply", action="store_true", help="without it every action is a dry run")
    parser.add_argument("--show", type=int, default=20)
    args = parser.parse_args(argv)

    batch = Path(args.batch)
    logs = Path(args.logs) if args.logs else batch / "logs"
    lists = study_lists(batch, Path(args.studies) if args.studies else None)
    ledger = scan_releases(Path(args.releases))
    studies = sorted({s for ordered in lists.values() for s in ordered})
    jobs = (
        {} if args.no_jobs else classify_failures(job_states(args.days), lists, ledger.live, logs)
    )

    if args.json:
        print(
            json.dumps(
                {
                    "studies_listed": len(studies),
                    "released": sorted(ledger.live),
                    "outstanding": [s for s in studies if s not in ledger.live],
                    "stranded": ledger.stranded,
                    "restore": [str(r.path) for r in ledger.keepers],
                    "prune": [str(r.path) for r in ledger.prunable],
                    "jobs": jobs,
                },
                indent=2,
            )
        )
    else:
        report(ledger, studies, jobs, args.show)

    if args.restore_quarantine or args.prune_quarantine:
        if not args.apply:
            print("\ndry run: nothing moved or deleted. add --apply to do it.")
        else:
            if args.restore_quarantine:
                print(f"\nrestored {restore(ledger)} director(ies)")
            if args.prune_quarantine:
                print(f"pruned {prune(ledger)} quarantined director(ies)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
