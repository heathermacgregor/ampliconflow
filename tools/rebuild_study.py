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
import os
import subprocess
import sys
import time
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
    taxonomy_reference = None
    identity_reference = None
    engine = None
    manifest_path = release / "manifest.json"
    if manifest_path.exists():
        try:
            processing = json.loads(manifest_path.read_text()).get("processing") or {}
            # Two references, two jobs. `reference` is the taxonomy reference the SINTAX call
            # needs; `comparability_reference` is the full-length UDB used to place reads.
            # Using the UDB for taxonomy produced a table with no labels at all.
            taxonomy_reference = processing.get("reference")
            identity_reference = (processing.get("comparability_reference")
                                  or processing.get("reference"))
            engine = processing.get("engine")
        except Exception:
            taxonomy_reference = identity_reference = None
    platform = ""
    median_length = None
    runs = release / "runs.parquet"
    if runs.exists():
        table = pd.read_parquet(runs)
        if "instrument_model" in table.columns and len(table):
            models = table["instrument_model"].dropna()
            if len(models):
                platform = str(models.iloc[0] or "")
    samples_path = release / "samples.parquet"
    if samples_path.exists():
        samples = pd.read_parquet(samples_path)
        if "qc_length_median" in samples.columns:
            values = pd.to_numeric(samples["qc_length_median"], errors="coerce").dropna()
            if len(values):
                median_length = float(values.median())
    long_read = (
        any(word in platform.upper() for word in ("PACBIO", "OXFORD", "NANOPORE", "SEQUEL", "MINION"))
        or (median_length is not None and median_length > 600)
    )
    return {"study": study, "marker": marker, "taxonomy_reference": taxonomy_reference,
            "identity_reference": identity_reference, "engine": engine,
            "platform": platform, "median_length": median_length, "long_read": long_read}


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
    parser.add_argument("--region", default=None,
                        help="V-region the paper states; overrides primer inference")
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
    table_mode = None
    cluster_identity = None
    if facts.get("long_read"):
        # DADA2's error model is built for short amplicons. On PacBio subreads it is both slow
        # and wrong, and raw subreads are not CCS reads to denoise in the first place. A 99%
        # OTU table is the honest table for this data until a CCS path exists.
        args.engine = "vsearch"
        table_mode = "otu"
        cluster_identity = 0.99
    elif args.engine == "auto":
        args.engine = facts.get("engine") or "dada2"
    work = args.work / f"{facts['study']}-rebuild"
    release_out = args.out / f"{facts['study']}-{args.release.name.split('-')[-1]}"
    log = args.work / f"{facts['study']}-rebuild.log"
    args.work.mkdir(parents=True, exist_ok=True)
    taxonomy_reference = args.reference or facts.get("taxonomy_reference")
    identity_reference = facts.get("identity_reference") or taxonomy_reference

    run_command = [
        args.ampflow, "run", facts["study"], "--source", "ena", "--download",
        "--out", str(work), "--marker", facts["marker"], "--engine", args.engine,
        "--jobs", str(args.jobs), "--threads", str(args.threads),
        "--max-reads", str(args.max_reads),
    ]
    if args.region:
        run_command += ["--region", args.region]
    if table_mode:
        run_command += ["--table-mode", table_mode]
    if cluster_identity:
        run_command += ["--cluster-identity", str(cluster_identity)]
    if taxonomy_reference:
        run_command += ["--taxonomy-ref", taxonomy_reference]
    if identity_reference:
        run_command += ["--identity-ref", identity_reference]
    publish_command = [args.ampflow, "publish", str(work), "--out", str(release_out)]
    plan = {"study": facts["study"], "marker": facts["marker"],
            "taxonomy_reference": taxonomy_reference,
            "identity_reference": identity_reference,
            "engine": args.engine,
            "region": args.region,
            "long_read": bool(facts.get("long_read")),
            "table_mode": table_mode or "asv",
            "work": str(work), "release": str(release_out),
            "commands": [run_command, publish_command]}
    print(json.dumps(plan, indent=1))
    if args.dry_run:
        return 0

    attempts = int(os.environ.get("REBUILD_ATTEMPTS", "3"))
    for stage, command in (("run", run_command), ("publish", publish_command)):
        code = run(command, stage=stage, log=log)
        # A dropped ENA connection is not a failed study. The run directory keeps what it
        # already downloaded, so an attempt costs the missing files, not the whole study.
        attempt = 1
        while code != 0 and stage == "run" and attempt < attempts:
            attempt += 1
            time.sleep(60)
            code = run(command, stage=f"run (attempt {attempt})", log=log)
        if code != 0:
            print(json.dumps({"status": "failed", "stage": stage, "exit": code,
                              "attempts": attempt, "log": str(log)}))
            return code
    code = run([args.ampflow, "qc-release", str(release_out)], stage="qc-release", log=log)
    print(json.dumps({"status": "ok" if code == 0 else "qc_failed",
                      "release": str(release_out), "log": str(log)}))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
