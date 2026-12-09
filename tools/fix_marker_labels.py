#!/usr/bin/env python3
"""Relabel releases whose marker was recorded as 16S but whose identity call says otherwise.

Five releases in the corpus are fungal ITS studies filed as 16S, because a bacterial primer
matched at low stringency while the ITS alignment was the real test. This rewrites the labels
in place: table and biom filenames, `target_gene`, `region` and `method_group` in runs.parquet,
and the study row. Nothing in the count data or the taxonomy is touched.

    python3 tools/fix_marker_labels.py <release-dir> [--apply]

Without `--apply` it prints what it would change.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import shutil
import sys

import pandas as pd

RIBOSOMAL = ("16S", "18S", "23S")


def plan(release: pathlib.Path) -> dict:
    samples_path = release / "samples.parquet"
    if not samples_path.exists():
        raise SystemExit(f"no samples.parquet in {release}")
    samples = pd.read_parquet(samples_path, columns=["qc_identity_call"])
    calls = samples["qc_identity_call"].dropna().astype(str).value_counts()
    if calls.empty:
        return {"skip": "no identity call recorded"}
    marker = str(calls.index[0])
    if marker in ("16S", "unknown") or marker not in ("18S", "ITS", "23S", "COI"):
        return {"skip": f"marker {marker} needs no change"}

    runs = pd.read_parquet(release / "runs.parquet")
    recorded = sorted(set(runs["target_gene"].dropna().astype(str)))
    renames = []
    for path in sorted((release / "tables").glob("*")):
        name = path.name
        if ".16s" not in name.lower():
            continue
        new = name.replace(".16s-", f".{marker.lower()}-").replace(".16s.", f".{marker.lower()}.")
        renames.append((path, path.with_name(new)))
    sequences = []
    for path in sorted((release / "sequences").glob("*")) if (release / "sequences").is_dir() else []:
        if ".16s" in path.name.lower():
            sequences.append((path, path.with_name(
                path.name.replace(".16s-", f".{marker.lower()}-").replace(".16s.", f".{marker.lower()}."))))

    return {"marker": marker, "call_counts": calls.to_dict(), "recorded_genes": recorded,
            "renames": renames, "sequences": sequences, "runs": runs}


def apply(release: pathlib.Path, changes: dict) -> None:
    marker = changes["marker"]
    runs = changes["runs"].copy()
    runs["target_gene"] = marker
    # ITS and protein-coding markers have no rRNA region, so the region column and the
    # method-group label both drop it. The old values came from a region classifier that
    # should never have seen these reads.
    if marker not in RIBOSOMAL:
        runs["region"] = None
        runs["method_group"] = marker
    runs.to_parquet(release / "runs.parquet", index=False)

    studies_path = release / "studies.parquet"
    if studies_path.exists():
        studies = pd.read_parquet(studies_path)
        studies["target_gene"] = marker
        if marker not in RIBOSOMAL and "region" in studies.columns:
            studies["region"] = None
        studies.to_parquet(studies_path, index=False)

    for old, new in changes["renames"] + changes["sequences"]:
        if new.exists() and new != old:
            raise SystemExit(f"refusing to overwrite {new}")
        old.rename(new)

    note = release / "MARKER_RELABEL.json"
    note.write_text(json.dumps({
        "relabelled_to": marker,
        "previous_target_gene": changes["recorded_genes"],
        "reason": ("identity call says this marker; the 16S label came from a bacterial primer "
                   "match after the marker alignment failed"),
        "renamed": [{"from": old.name, "to": new.name}
                    for old, new in changes["renames"] + changes["sequences"]],
    }, indent=2) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=pathlib.Path)
    parser.add_argument("--apply", action="store_true",
                        help="write the changes; without it only report")
    args = parser.parse_args(argv)

    changes = plan(args.release)
    if "skip" in changes:
        print(f"{args.release.name}: skipped ({changes['skip']})")
        return 0
    print(f"{args.release.name}: {changes['marker']} "
          f"({changes['call_counts']}), recorded as {changes['recorded_genes']}")
    for old, new in changes["renames"] + changes["sequences"]:
        print(f"  rename {old.name} -> {new.name}")
    print(f"  runs.parquet: target_gene -> {changes['marker']}"
          + ("" if changes["marker"] in RIBOSOMAL else ", region -> null, method_group -> marker"))
    if args.apply:
        apply(args.release, changes)
        print("  applied")
    else:
        print("  dry run (pass --apply to write)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
