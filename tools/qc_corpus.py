"""Run post-release QC across many releases and write one table.

The point is coverage, not a pass: a check that never fires, or fires on every study, is a
check that is not measuring anything. Run it over the corpus, sort by verdict, and read the
distribution.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))



def scan_one(release: Path) -> dict:
    """One release's QC row, in a worker process. Releases are independent, so the census
    parallelises cleanly; the parquet reads are the cost, not the statistics."""
    started = time.time()
    try:
        from ampliconflow.downstream.postqc import release_qc, release_qc_light

        if os.environ.get("AMPFLOW_QC_LIGHT") == "1":
            qc = release_qc_light(release)
            context = None
        else:
            from ampliconflow.downstream.runner import context_for_release

            context = context_for_release(release)
            qc = release_qc(context)
        failing = [check.name for check in qc.checks if check.status == "fail"]
        warning = [check.name for check in qc.checks if check.status == "warn"]
        missing = [check.name for check in qc.checks if check.status == "not_recorded"]
        return {
            "dataset": release.name,
            "samples": int(context.n_samples) if context else light_samples(release),
            "features": int(context.n_features) if context else light_features(release),
            "verdict": qc.verdict,
            "pass": qc.counts["pass"],
            "warn": qc.counts["warn"],
            "fail": qc.counts["fail"],
            "not_recorded": qc.counts["not_recorded"],
            "failing": ",".join(failing),
            "warning": ",".join(warning[:6]),
            "not_recorded_checks": ",".join(missing[:6]),
            "seconds": round(time.time() - started, 1),
        }
    except Exception as error:
        return {"dataset": release.name, "verdict": "error",
                "failing": f"{type(error).__name__}: {error}"}


def _summary_counts(release: Path) -> dict:
    try:
        return json.loads((release / "summary.json").read_text()).get("counts") or {}
    except Exception:
        return {}


def light_samples(release: Path) -> int:
    return int(_summary_counts(release).get("samples") or 0)


def light_features(release: Path) -> int:
    return int(_summary_counts(release).get("features") or 0)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=None)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--out", type=Path, default=Path("qc_corpus.tsv"))
    parser.add_argument("--jobs", type=int, default=0,
                        help="worker processes; 0 uses the CPU count")
    parser.add_argument("--fast", action="store_true",
                        help="skip the per-release batch scan; a census of failures")
    args = parser.parse_args()

    root = args.directory or Path("/home/macgregor/.openclaw/workspace/metal16s_releases")
    releases = sorted(path for path in root.iterdir()
                      if path.is_dir() and (path / "samples.parquet").exists())

    if args.fast:
        os.environ["AMPFLOW_QC_FAST"] = "1"
    workers = args.jobs or min(4, os.cpu_count() or 1)
    columns = ["dataset", "samples", "features", "verdict", "pass", "warn", "fail",
               "not_recorded", "failing", "warning", "not_recorded_checks", "seconds"]
    done = set()
    if args.out.exists():
        for line in args.out.read_text().splitlines()[1:]:
            if line.split("\t"):
                done.add(line.split("\t")[0])
    releases = [release for release in releases if release.name not in done]
    if args.limit:
        # Limit means new work, not the first N names: otherwise a resumed run with --limit
        # selects releases that are already in the file and does nothing.
        releases = releases[: args.limit]
    print(f"{len(done)} already in {args.out.name}, {len(releases)} to go", file=sys.stderr)

    rows = []
    args.out.parent.mkdir(parents=True, exist_ok=True)
    mode = "a" if done else "w"
    with args.out.open(mode) as handle:
        if not done:
            handle.write("\t".join(columns) + "\n")

        def emit(position: int, row: dict) -> None:
            rows.append(row)
            handle.write("\t".join(str(row.get(name, "")) for name in columns) + "\n")
            handle.flush()
            print(f"{position}/{len(releases)} {row['dataset']} {row.get('verdict')}",
                  file=sys.stderr)

        try:
            # One release per worker lifetime: the count matrix of a large study is hundreds
            # of megabytes, and reusing a worker across releases accumulated it until the
            # kernel killed one at release 207.
            with ProcessPoolExecutor(max_workers=workers, max_tasks_per_child=1) as pool:
                for position, row in enumerate(pool.map(scan_one, releases), start=1):
                    emit(position, row)
        except Exception as error:
            # A worker can be killed by the OOM killer on a large release. The rows already
            # written stay, and the rest are finished serially rather than lost.
            print(f"pool failed ({type(error).__name__}); continuing serially", file=sys.stderr)
            remaining = releases[len(rows):]
            for position, release in enumerate(remaining, start=len(rows) + 1):
                emit(position, scan_one(release))
    summary = {}
    for row in rows:
        summary[row.get("verdict", "error")] = summary.get(row.get("verdict", "error"), 0) + 1
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
