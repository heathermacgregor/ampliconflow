#!/usr/bin/env python3
"""Band-fit audit for region calls: the acceptance check for region assignment.

For every run directory it reads the manifest's cohort labels and the run's QC
reports, then asks one question per run: does the run's own median read length sit
inside the band its label implies?

Outputs a per-run TSV and a per-study summary, so a study whose label disagrees with
its lengths is visible rather than hidden behind a name.

Usage:
  python3 tools/region_audit.py --runs /path/to/ampliconflow-runs --out region_audit.tsv
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys
from collections import Counter, defaultdict

# The tool must run where the runs are, which is not always the repo. Prefer the
# package, fall back to the same table so a checkout-free run still works.
FALLBACK_BANDS = {
    "V1-V2": (300, 400),
    "V3": (150, 200),
    "V3-V4": (400, 500),
    "V4": (250, 350),
    "V5-V6": (250, 350),
    "V6-V8": (400, 500),
    "V9": (100, 150),
}
try:
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
    from ampliconflow.qc.subfragment import expected_amplicon  # noqa: E402
except Exception:  # pragma: no cover - the fallback is the point
    def expected_amplicon(region: str):
        return FALLBACK_BANDS.get(region)

SLACK = 50


def labels_of(manifest: dict) -> list[str]:
    out = []
    for c in manifest.get("cohorts") or []:
        out.append(str(c).replace("16S ", "").strip())
    return out


def median_length(run_dir: str) -> float | None:
    for qf in sorted(glob.glob(os.path.join(run_dir, "qc", "*.json"))):
        try:
            reads = (json.load(open(qf)) or {}).get("reads") or {}
        except Exception:
            continue
        med = reads.get("length_median")
        if isinstance(med, (int, float)):
            return float(med)
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", default="region_audit.tsv")
    args = ap.parse_args()

    rows = []
    for run_dir in sorted(glob.glob(os.path.join(args.runs, "*"))):
        mf = os.path.join(run_dir, "manifest.json")
        if not os.path.exists(mf):
            continue
        try:
            manifest = json.load(open(mf))
        except Exception:
            continue
        study = os.path.basename(run_dir)
        labels = labels_of(manifest)
        med = median_length(run_dir)
        known = [l for l in labels if l and l.lower() != "region unknown"]
        bands = [b for b in (expected_amplicon(l) for l in known) if b]
        if med is None:
            verdict = "no_length"
        elif not bands:
            verdict = "no_band"
        else:
            low = min(b[0] for b in bands) - SLACK
            high = max(b[1] for b in bands) + SLACK
            verdict = "in_band" if low <= med <= high else ("over_ceiling" if med > high else "under_floor")
        rows.append((study, ";".join(labels) or "<none>", med, verdict))

    with open(args.out, "w") as fh:
        fh.write("study\tlabels\tmedian_length\tverdict\n")
        for study, labels, med, verdict in rows:
            fh.write(f"{study}\t{labels}\t{med if med is not None else ''}\t{verdict}\n")

    counts = Counter(v for _, _, _, v in rows)
    per_study = defaultdict(Counter)
    for study, _, _, verdict in rows:
        per_study[study][verdict] += 1

    print(f"runs audited: {len(rows)}")
    for verdict, n in counts.most_common():
        print(f"  {verdict:14} {n:5}  {n / max(1, len(rows)):.1%}")
    risky = [s for s, c in per_study.items() if c.get("over_ceiling")]
    print(f"studies with any over-ceiling run (would drop samples): {len(risky)}")
    for s in sorted(risky)[:10]:
        c = per_study[s]
        print(f"  {s}: over {c['over_ceiling']}, in band {c['in_band']}, no band {c['no_band']}")
    print(f"written {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
