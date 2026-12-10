"""Run post-release QC across many releases and write one table.

The point is coverage, not a pass: a check that never fires, or fires on every study, is a
check that is not measuring anything. Run it over the corpus, sort by verdict, and read the
distribution.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ampliconflow.downstream.postqc import release_qc  # noqa: E402
from ampliconflow.downstream.runner import context_for_release  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=None)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--out", type=Path, default=Path("qc_corpus.tsv"))
    parser.add_argument("--fast", action="store_true",
                        help="skip the per-release batch scan; a census of failures")
    args = parser.parse_args()

    root = args.directory or Path("/home/macgregor/.openclaw/workspace/metal16s_releases")
    releases = sorted(path for path in root.iterdir()
                      if path.is_dir() and (path / "samples.parquet").exists())
    if args.limit:
        releases = releases[: args.limit]

    if args.fast:
        import os

        os.environ["AMPFLOW_QC_FAST"] = "1"
    rows = []
    for position, release in enumerate(releases, start=1):
        started = time.time()
        try:
            context = context_for_release(release)
            qc = release_qc(context)
            failing = [check.name for check in qc.checks if check.status == "fail"]
            warning = [check.name for check in qc.checks if check.status == "warn"]
            missing = [check.name for check in qc.checks if check.status == "not_recorded"]
            rows.append({
                "dataset": release.name,
                "samples": int(context.n_samples),
                "features": int(context.n_features),
                "verdict": qc.verdict,
                "pass": qc.counts["pass"],
                "warn": qc.counts["warn"],
                "fail": qc.counts["fail"],
                "not_recorded": qc.counts["not_recorded"],
                "failing": ",".join(failing),
                "warning": ",".join(warning[:6]),
                "not_recorded_checks": ",".join(missing[:6]),
                "seconds": round(time.time() - started, 1),
            })
        except Exception as error:
            rows.append({"dataset": release.name, "verdict": "error",
                         "failing": f"{type(error).__name__}: {error}"})
        print(f"{position}/{len(releases)} {release.name} {rows[-1].get('verdict')}",
              file=sys.stderr)

    if rows:
        columns = sorted({name for row in rows for name in row})
        with args.out.open("w") as handle:
            handle.write("\t".join(columns) + "\n")
            for row in rows:
                handle.write("\t".join(str(row.get(name, "")) for name in columns) + "\n")
    summary = {}
    for row in rows:
        summary[row.get("verdict", "error")] = summary.get(row.get("verdict", "error"), 0) + 1
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
