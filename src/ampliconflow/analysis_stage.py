"""Run the downstream statistics as part of publishing, and write them into the release.

Every release should answer the basic ecological questions without anyone re-running an
analysis: is there structure, do the declared groups differ, and does that survive the
distance metric. This module produces that, writes it under `analysis/`, and records the
chain of steps that produced each number.

Failure policy: analysis is an annex, like the tree. If numpy or R is missing, or the table
is too small for a test to mean anything, the release is still written and the analysis
directory says what was skipped and why. A release that cannot be built because statistics
were unavailable would be a worse outcome than a release with an honest gap.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Mapping

from .provenance import Step, digest, record
from .storage import formats

# Factors with more levels than this are usually identifiers or free text, not groupings.
MAX_LEVELS = 20
# Bound the work: each factor costs three permutation tests at the configured count.
MAX_FACTORS = 6
PERMUTATIONS = 199


def _candidate_factors(samples: list[str], metadata: Mapping[str, Mapping[str, Any]]) -> list[str]:
    """Covariates usable as grouping factors: present, few levels, more than one level."""
    if not samples:
        return []
    columns: dict[str, set[str]] = {}
    missing: dict[str, int] = {}
    for sample in samples:
        row = metadata.get(sample) or {}
        for key, value in row.items():
            if value in (None, ""):
                missing[key] = missing.get(key, 0) + 1
                continue
            columns.setdefault(key, set()).add(str(value))
    factors = []
    for key, levels in columns.items():
        if missing.get(key, 0):
            continue  # a factor with gaps would silently shrink the sample set
        if 2 <= len(levels) <= MAX_LEVELS:
            factors.append(key)
    # Prefer the columns that look like design variables over long free-text fields.
    factors.sort(key=lambda key: (len(columns[key]), key))
    return factors[:MAX_FACTORS]


def _read_tree(run_dir: Path) -> str | None:
    for candidate in (run_dir / "tree" / "tree.nwk", run_dir / "tree" / "tree.nwk.gz"):
        if candidate.is_file():
            try:
                if candidate.suffix == ".gz":
                    import gzip

                    with gzip.open(candidate, "rt", encoding="utf-8") as handle:
                        return handle.read()
                return candidate.read_text(encoding="utf-8")
            except OSError:
                return None
    return None


def write_analysis(
    out_dir: Path,
    counts_by_sample: Mapping[str, Mapping[str, int]],
    sample_rows: Mapping[str, Mapping[str, Any]],
    *,
    tree_newick: str | None = None,
    permutations: int = PERMUTATIONS,
    seed: int = 1,
) -> dict[str, Any]:
    """Compute the standard analyses and write `analysis/` into the release."""
    directory = Path(out_dir) / "analysis"
    # A republish must not inherit the previous run's files: stale names (indval-2,
    # permdisp-4) would be hashed into the manifest and read as current results.
    if directory.is_dir():
        import shutil

        shutil.rmtree(directory)
    directory.mkdir(parents=True, exist_ok=True)
    counts = {sample: dict(row) for sample, row in counts_by_sample.items()}
    samples = [sample for sample in counts if sample in sample_rows]
    summary: dict[str, Any] = {
        "samples": len(samples),
        "features": len({f for row in counts.values() for f in row}),
        "permutations": permutations,
        "seed": seed,
        "pipeline": "ampliconflow",
    }
    if len(samples) < 2:
        summary["status"] = "skipped"
        summary["reason"] = "fewer than 2 samples with both counts and metadata"
        (directory / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        return summary

    try:
        from .analysis import analyse
    except Exception as error:  # noqa: BLE001 - a missing dependency is a skip, not a crash
        summary["status"] = "skipped"
        summary["reason"] = f"analysis unavailable: {type(error).__name__}: {error}"
        (directory / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        return summary

    factors = _candidate_factors(samples, sample_rows)
    summary["factors"] = factors
    subset = {sample: counts[sample] for sample in samples}
    metadata = {sample: dict(sample_rows[sample]) for sample in samples}
    try:
        results = analyse(subset, metadata, factors=factors, permutations=permutations,
                          seed=seed, newick=tree_newick)
    except Exception as error:  # noqa: BLE001 - one bad table must not lose the release
        summary["status"] = "failed"
        summary["reason"] = f"{type(error).__name__}: {error}"
        (directory / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        return summary

    written: list[dict[str, Any]] = []
    for result in results:
        name = result.name
        suffix = 1
        target = directory / f"{name}.json"
        while target.exists():
            suffix += 1
            target = directory / f"{name}-{suffix}.json"
        payload = result.as_dict()
        target.write_text(json.dumps(payload, indent=2) + "\n")
        written.append({"analysis": name, "file": target.name, "status": result.status})
    summary["status"] = "ok"
    summary["analyses"] = written

    # Record the analyses in their own chain so a reader can follow an ordination back to the
    # distance and the transform that produced it.
    chain_path = directory / "provenance.jsonl"
    parent = None
    for index, entry in enumerate(results, start=1):
        step = Step(
            stage=f"analysis:{entry.name}",
            tool="ampliconflow.analysis (numpy)",
            tool_version=summary.get("pipeline_version"),
            params={**entry.params, "permutations": entry.params.get("permutations", permutations)},
            inputs=[],
            outputs=[],
            command="ampflow publish",
            note=f"chain=analysis; status={entry.status}"
                 + (f"; reason={entry.reason}" if entry.reason else ""),
            step_id=f"analysis-{index:03d}",
            parent=parent,
        )
        with chain_path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(step.as_dict()) + "\n")
        parent = step.step_id

    summary["provenance"] = {
        "file": chain_path.name,
        "sha256": digest(chain_path)["sha256"],
        "steps": len(results),
    }
    (directory / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary
