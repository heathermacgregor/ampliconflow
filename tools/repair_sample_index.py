"""Write the missing `tables/sample_index.tsv` where, and only where, it is provable.

Every release published before the writer existed lacks the row-to-sample mapping, so the QC
fails 250 of 251 releases on it. For most of them the mapping is not lost: the count table
indexes rows 0..n-1 in the same order as `samples.parquet`, which is how publish enumerated
them. Where the indices fit inside the sample count, the file can be written exactly.

Where they do not fit, the table was built against a different sample set and no mapping can
be recovered without guessing. Those are reported and left alone.

Usage:
    python tools/repair_sample_index.py            # report
    python tools/repair_sample_index.py --write    # write the mapping where provable
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def assess(release: Path) -> dict:
    tables = sorted((release / "tables").glob("*.parquet"))
    samples_path = release / "samples.parquet"
    if not tables or not samples_path.exists():
        return {"status": "no_table", "reason": "no count table or no samples.parquet"}
    try:
        index = pd.read_parquet(tables[0], columns=["sample_index"]).dropna()
        samples = pd.read_parquet(samples_path, columns=["sample_accession"])
    except Exception as error:
        return {"status": "unreadable", "reason": f"{type(error).__name__}: {error}"}
    if index.empty:
        return {"status": "no_table", "reason": "the count table has no rows"}
    low, high = int(index["sample_index"].min()), int(index["sample_index"].max())
    if low < 0 or high >= len(samples):
        return {"status": "exceeds",
                "reason": f"indices {low}..{high} against {len(samples)} samples; a rebuild "
                          f"is the only honest fix"}
    return {"status": "provable", "samples": len(samples), "low": low, "high": high}


def write_mapping(release: Path) -> None:
    samples = pd.read_parquet(release / "samples.parquet", columns=["sample_accession"])
    target = release / "tables" / "sample_index.tsv"
    rows = "".join(f"{index}\t{sample}\n"
                   for index, sample in enumerate(samples["sample_accession"].astype(str)))
    target.write_text("sample_index\tsample_accession\n" + rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?",
                        default=Path("/home/macgregor/.openclaw/workspace/metal16s_releases"))
    parser.add_argument("--write", action="store_true", help="write the mapping where provable")
    parser.add_argument("--out", type=Path,
                        default=Path("/home/macgregor/.openclaw/workspace/tmp/sample_index_repair.tsv"))
    args = parser.parse_args()

    rows = []
    for release in sorted(path for path in args.directory.iterdir() if path.is_dir()):
        if not (release / "samples.parquet").exists():
            continue
        result = assess(release)
        written = False
        if args.write and result["status"] == "provable":
            try:
                write_mapping(release)
                written = True
            except Exception as error:
                result = {"status": "write_failed",
                          "reason": f"{type(error).__name__}: {error}"}
        rows.append({"dataset": release.name, "status": result["status"],
                     "written": written, "reason": result.get("reason", "")})

    counts: dict[str, int] = {}
    for row in rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as handle:
        handle.write("dataset\tstatus\twritten\treason\n")
        for row in rows:
            handle.write(f"{row['dataset']}\t{row['status']}\t{row['written']}\t"
                         f"{row['reason']}\n")
    print(json.dumps({"releases": len(rows), "by_status": counts,
                      "written": sum(1 for row in rows if row["written"])}, indent=1))
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
