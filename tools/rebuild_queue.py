"""Turn a QC census into a rebuild queue, with the reason and the action for each release.

A census that says "163 releases fail" is a number. This says which file is missing, whether
it can be written without rebuilding, and which step fixes it. The mapping is deliberately
conservative: an action is only "repair" when the data needed already exists in the release,
and everything else is "rebuild" with the reason.

Usage:
    python tools/rebuild_queue.py qc_corpus_all.tsv --out rebuild_queue.tsv
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

# Failure -> what actually fixes it.
ACTIONS = {
    "sample_index": ("rebuild", "sample_index.tsv missing and the indices exceed the sample "
                                "count, so the row mapping cannot be reconstructed"),
    "metadata_environment_term": ("metadata", "no environment term on the samples; recover "
                                              "from the paper or ENA attributes, or rebuild"),
    "metadata_collection_date": ("metadata", "no collection date; recover or rebuild"),
    "matrix_present": ("rebuild", "no usable count matrix in the release"),
    "run_identifiers": ("review", "runs point at samples the release does not contain"),
    "region_split": ("rebuild", "the study was split by an inferred, unbalanced region"),
    "per_sample_depth": ("review", "a sample has no reads or too few to analyse"),
    "taxonomy_coverage": ("rebuild", "most features have no phylum; the reference or marker "
                                     "was wrong for the data"),
}


def classify(failing: str) -> list[tuple[str, str]]:
    out = []
    for name in [item for item in failing.split(",") if item]:
        out.append(ACTIONS.get(name, ("review", f"{name} failed")))
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("census", type=Path)
    parser.add_argument("--out", type=Path, default=Path("rebuild_queue.tsv"))
    args = parser.parse_args()

    rows = []
    for line in args.census.read_text().splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        dataset, verdict, failing = parts[0], parts[3], parts[8]
        if verdict not in ("fail", "warn", "error"):
            continue
        actions = classify(failing) or [("review", "no failing check recorded")]
        kinds = sorted({kind for kind, _ in actions})
        rows.append({
            "dataset": dataset,
            "verdict": verdict,
            "actions": ",".join(kinds),
            "reasons": " | ".join(reason for _, reason in actions)[:300],
        })

    order = {"rebuild": 0, "metadata": 1, "review": 2}
    rows.sort(key=lambda row: (order.get(row["actions"].split(",")[0], 9), row["dataset"]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as handle:
        handle.write("dataset\tverdict\tactions\treasons\n")
        for row in rows:
            handle.write("\t".join(row[name] for name in
                                   ("dataset", "verdict", "actions", "reasons")) + "\n")

    kinds = Counter(row["actions"] for row in rows)
    reasons = Counter()
    for row in rows:
        for reason in row["reasons"].split(" | "):
            reasons[reason] += 1
    print(json.dumps({"releases": len(rows), "by_action": dict(kinds),
                      "top_reasons": reasons.most_common(5)}, indent=1))
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
