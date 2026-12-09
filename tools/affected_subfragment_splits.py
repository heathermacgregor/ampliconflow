"""Find releases that were split by an inferred, unbalanced subfragment.

The rule changed: a region that was guessed may not decide on its own that a study is two
methods. This finds the releases built under the old rule, so they can be rerun rather than
silently kept.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import pandas as pd


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?",
                        default=Path("/home/macgregor/.openclaw/workspace/metal16s_releases"))
    parser.add_argument("--out", type=Path,
                        default=Path("/home/macgregor/.openclaw/workspace/tmp/affected_splits.tsv"))
    parser.add_argument("--min-runs", type=int, default=5)
    parser.add_argument("--min-share", type=float, default=0.15)
    args = parser.parse_args()

    rows = []
    for release in sorted(path for path in args.directory.iterdir() if path.is_dir()):
        runs_path = release / "runs.parquet"
        if not runs_path.exists():
            continue
        try:
            runs = pd.read_parquet(runs_path)
        except Exception:
            continue
        if "region" not in runs.columns or "method_group" not in runs.columns:
            continue
        groups = runs.groupby("method_group").size()
        if len(groups) < 2:
            continue
        # Only region splits matter here. Groups that differ by chemistry but share a region
        # are a different question, and this script must not inflate the list with them.
        region_of = {label: sorted({str(value) for value in
                                    runs.loc[runs["method_group"] == label, "region"].dropna()})
                     for label in groups.index}
        if len({tuple(values) for values in region_of.values()}) < 2:
            continue
        total = int(groups.sum())
        small = {label: int(count) for label, count in groups.items()
                 if count < args.min_runs or count / total < args.min_share}
        regions = sorted({str(value) for value in runs["region"].dropna().unique()})
        # A declared region splits legitimately; the manifest's paper method record is the
        # only place a release can say so.
        declared = False
        methods_path = release / "metadata" / f"{release.name.split('-')[0]}.paper-methods.json"
        if methods_path.exists():
            try:
                record = json.loads(methods_path.read_text())
                declared = bool(record.get("region")) and record.get("region_basis") in (
                    "primers", "text", "abstract")
            except Exception:
                declared = False
        if small and not declared:
            rows.append({
                "dataset": release.name,
                "runs": total,
                "groups": len(groups),
                "smallest_group": min(groups),
                "small_groups": ",".join(f"{label}={count}" for label, count in small.items()),
                "regions": ",".join(regions),
                "declared_region": declared,
            })

    rows.sort(key=lambda row: row["smallest_group"])
    if rows:
        columns = list(rows[0])
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w") as handle:
            handle.write("\t".join(columns) + "\n")
            for row in rows:
                handle.write("\t".join(str(row[name]) for name in columns) + "\n")
    print(json.dumps({"checked": "releases with more than one method group",
                      "affected": len(rows), "out": str(args.out)}))
    counts = Counter(row["smallest_group"] for row in rows)
    print("smallest group sizes:", dict(sorted(counts.items())))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
