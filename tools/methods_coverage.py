"""How much of the paper's methods the releases actually carry, and how well it agrees."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import pandas as pd

FIELDS = ("region", "primers", "platforms", "extraction_kits", "pcr_cycles", "read_length")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?",
                        default=Path("/home/macgregor/.openclaw/workspace/metal16s_releases"))
    args = parser.parse_args()

    rows = []
    for release in sorted(path for path in args.directory.iterdir() if path.is_dir()):
        study = release.name.split("-")[0]
        path = release / "metadata" / f"{study}.paper-methods.json"
        record = {}
        if path.exists():
            try:
                record = json.loads(path.read_text())
            except Exception:
                record = {}
        present = [name for name in FIELDS if record.get(name)]
        region = str(record.get("region") or "")
        runs_region = []
        runs_path = release / "runs.parquet"
        if runs_path.exists():
            try:
                runs = pd.read_parquet(runs_path)
                if "region" in runs.columns:
                    runs_region = sorted({str(value) for value in runs["region"].dropna()})
            except Exception:
                pass
        normalised = {value.upper().replace(" ", "") for value in runs_region}
        agrees = None
        if region and normalised:
            agrees = any(region.upper().replace(" ", "") in value or value in region.upper()
                         for value in normalised)
        rows.append({
            "dataset": release.name,
            "has_record": bool(record),
            "status": record.get("status"),
            "fields": len(present),
            "missing": ",".join(name for name in FIELDS if not record.get(name)),
            "region": region,
            "region_basis": record.get("region_basis"),
            "runs_region": ",".join(runs_region),
            "region_agrees": agrees,
            "text_chars": record.get("text_chars"),
        })

    frame = pd.DataFrame(rows)
    total = len(frame)
    with_record = int(frame["has_record"].sum())
    print(f"releases: {total}, with a paper-methods record: {with_record} "
          f"({with_record/total:.0%})")
    print("status:", frame.loc[frame['has_record'], 'status'].value_counts().to_dict())
    print("fields per record:", frame.loc[frame['has_record'], 'fields'].value_counts()
          .sort_index().to_dict())
    print("region basis:", frame.loc[frame['has_record'], 'region_basis'].value_counts().to_dict())
    compared = frame[frame["region"].astype(bool) & frame["runs_region"].astype(bool)]
    if len(compared):
        print(f"region agreement where both exist: {int(compared['region_agrees'].sum())}"
              f"/{len(compared)}")
    print("missing-field totals:", Counter(
        name for value in frame["missing"].fillna("") for name in value.split(",") if name))
    out = Path("/home/macgregor/.openclaw/workspace/tmp/methods_coverage.tsv")
    frame.to_csv(out, sep="\t", index=False)
    print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
