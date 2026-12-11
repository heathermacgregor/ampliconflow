"""Rebuild a study from ENA and publish it, for the releases a repair cannot fix.

The releases that need this are the ones whose count table cannot be tied to their samples:
the table was built against a different sample set, so no mapping file can be written. The
only honest fix is to redo the study from the reads.

What the tool does, in order, and stops at the first failure:

1. read the study accession and marker from the existing release;
2. run the pipeline from ENA into a work directory (download, QC, trim, denoise, taxonomy);
3. publish the run into a new release directory;
4. write the post-release QC report.

Each stage's output is left in place, and the tool is resumable: an existing run directory
means the pipeline reuses what it already has.

Usage:
    python tools/rebuild_study.py <release-dir> --work /scratch/rebuilds --out /releases
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402


def study_of(release: Path) -> dict:
    """Accession, marker and reference, from the release itself."""
    samples = pd.read_parquet(release / "samples.parquet")
    study = (str(samples["study_accession"].iloc[0])
             if "study_accession" in samples.columns else release.name.split("-")[0])
    marker = "16S"
    runs = release / "runs.parquet"
    if runs.exists():
        table = pd.read_parquet(runs)
        if "target_gene" in table.columns and len(table):
            marker = str(table["target_gene"].dropna().iloc[0]) or "16S"
    reference = None
    engine = None
    manifest_path = release / "manifest.json"
    if manifest_path.exists():
        try:
            processing = json.loads(manifest_path.read_text()).get("processing") or {}
            reference = processing.get("comparability_reference") or processing.get("reference")
            engine = processing.get("engine")
        except Exception:
            reference = None
    return {"study": study, "marker": marker, "reference": reference, "engine": engine}


def run(command: list[str], *, stage: str, log: Path) -> int:
    with log.open("a") as handle:
        handle.write(f"\n== {stage} :: {' '.join(command)}\n")
        handle.flush()
        completed = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, text=True)
        handle.write(f"== {stage} exit={completed.returncode}\n")
    return completed.returncode


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("--work", type=Path, required=True, help="where the run directory goes")
    parser.add_argument("--out", type=Path, required=True, help="where the release goes")
    parser.add_argument("--ampflow", default="ampflow")
    parser.add_argument("--engine", default="auto",
                        help="'auto' uses the engine the release recorded, so a vsearch study "
                             "is not rebuilt with the slower DADA2 path")
    parser.add_argument("--jobs", type=int, default=8, help="runs processed in parallel")
    parser.add_argument("--threads", type=int, default=4, help="threads per engine call")
    parser.add_argument("--max-reads", type=int, default=2000,
                        help="reads sampled per run for QC and the identity check")
    parser.add_argument("--reference", default=None)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    facts = study_of(args.release)
    if args.engine == "auto":
        args.engine = facts.get("engine") or "dada2"
    work = args.work / f"{facts['study']}-rebuild"
    release_out = args.out / f"{facts['study']}-{args.release.name.split('-')[-1]}"
    log = args.work / f"{facts['study']}-rebuild.log"
    args.work.mkdir(parents=True, exist_ok=True)
    reference = args.reference or facts["reference"]

    run_command = [
        args.ampflow, "run", facts["study"], "--source", "ena", "--download",
        "--out", str(work), "--marker", facts["marker"], "--engine", args.engine,
        "--jobs", str(args.jobs), "--threads", str(args.threads),
        "--max-reads", str(args.max_reads),
    ]
    if reference:
        run_command += ["--taxonomy-ref", reference, "--identity-ref", reference]
    publish_command = [args.ampflow, "publish", str(work), "--out", str(release_out)]
    plan = {"study": facts["study"], "marker": facts["marker"], "reference": reference,
            "engine": args.engine,
            "work": str(work), "release": str(release_out),
            "commands": [run_command, publish_command]}
    print(json.dumps(plan, indent=1))
    if args.dry_run:
        return 0

    for stage, command in (("run", run_command), ("publish", publish_command)):
        code = run(command, stage=stage, log=log)
        if code != 0:
            print(json.dumps({"status": "failed", "stage": stage, "exit": code,
                              "log": str(log)}))
            return code
    code = run([args.ampflow, "qc-release", str(release_out)], stage="qc-release", log=log)
    print(json.dumps({"status": "ok" if code == 0 else "qc_failed",
                      "release": str(release_out), "log": str(log)}))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
