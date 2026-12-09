"""Unreported batch effects: find the technical splits nobody wrote down.

A study declares its treatment, site and time. It rarely declares that half the samples were
sequenced on a different instrument, submitted in a different accession block, or processed
with a different kit, and those are exactly the splits that dominate a compositional table.

This module looks for them without being told where to look. Every candidate column that
could carry technical structure is tested against the community: the share of Aitchison
dissimilarity it explains, whether it is entangled with the study factor, and how many
levels it has. A candidate that explains a real share and is not the study factor is reported
as an unreported batch, with the numbers, rather than silently adjusted away.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from .permutation import permanova
from .spieceasi import clr

# Columns that name a study variable rather than a technical one. Testing one of these and
# reporting it as a batch would be a category error.
STUDY_COLUMNS = ("environment_term", "treatment", "site", "compartment", "drought", "disease",
                 "host", "depth", "season", "timepoint", "condition", "land_use")
R2_THRESHOLD = 0.10
PERMUTATIONS = 99


def _partition(values) -> tuple[int, ...]:
    order: dict[str, int] = {}
    return tuple(order.setdefault(str(value), len(order)) for value in values)


def _cramers_v(left, right) -> float:
    table = pd.crosstab(pd.Series(left), pd.Series(right))
    if table.size == 0:
        return 0.0
    observed = table.to_numpy(dtype=float)
    total = observed.sum()
    if total == 0:
        return 0.0
    expected = np.outer(observed.sum(axis=1), observed.sum(axis=0)) / total
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2 = np.nansum((observed - expected) ** 2 / expected)
    k = min(observed.shape) - 1
    return float(np.sqrt(chi2 / (total * k))) if k > 0 else 0.0


def _accession_blocks(values: list[str]) -> list[str]:
    """Submission blocks, from gaps in the numeric part of the accession.

    Archives issue accessions in blocks when a study is submitted in waves, and a wave is a
    sequencing batch even when nothing in the metadata says so.
    """
    numbers = []
    for value in values:
        match = re.search(r"(\d+)$", str(value))
        numbers.append(int(match.group(1)) if match else None)
    if any(number is None for number in numbers):
        return ["block:unknown"] * len(values)
    ordered = sorted(set(numbers))
    block_of: dict[int, int] = {}
    block = 0
    previous = None
    for number in ordered:
        if previous is not None and number - previous > 500:
            block += 1
        block_of[number] = block
        previous = number
    return [f"block:{block_of[number]}" for number in numbers]


def _candidates(context) -> dict[str, list[str]]:
    """Columns worth testing, with one value per sample."""
    root = Path(context.release)
    samples = context.samples
    runs = None
    try:
        runs = pd.read_parquet(root / "runs.parquet")
    except Exception:
        runs = None
    out: dict[str, list[str]] = {}

    accessions = [str(value) for value in samples["sample_accession"].tolist()]
    out["submission_block"] = _accession_blocks(accessions)

    for name in samples.columns:
        lower = str(name).lower()
        if any(word in lower for word in ("qc_", "instrument", "center", "batch",
                                          "plate", "kit", "lane", "flowcell")):
            values = [str(value) for value in samples[name].tolist()]
            if 2 <= len(set(values)) <= max(30, len(values) // 3):
                out[str(name)] = values
        elif lower == "collection_date":
            out["collection_date"] = [str(value) for value in samples[name].tolist()]

    if runs is not None and "sample_accession" in runs.columns:
        per_sample: dict[str, dict[str, str]] = {}
        for _, row in runs.iterrows():
            sample = str(row["sample_accession"])
            for column in ("instrument_model", "library_layout", "source", "platform",
                           "library_selection", "extraction_kit"):
                if column in runs.columns and str(row.get(column, "")) not in ("", "nan", "None"):
                    per_sample.setdefault(sample, {})[column] = str(row[column])
        for column in ("instrument_model", "library_layout", "source", "platform",
                       "extraction_kit"):
            values = [per_sample.get(accession, {}).get(column, "unknown")
                      for accession in accessions]
            if len(set(values)) > 1:
                out[column] = values
    return out


def batch_scan(context, *, study_column: str | None = None) -> dict:
    """Test every candidate technical split against the community, and flag the unreported."""
    samples = context.samples
    counts = np.asarray(context.counts, dtype=float)
    if counts.shape[0] < 6:
        return {"available": False, "reason": "too few samples to estimate a batch effect"}

    study_column = study_column or next(
        (name for name in STUDY_COLUMNS if name in samples.columns), None)
    study_values = ([str(value) for value in samples[study_column].tolist()]
                    if study_column else None)

    try:
        matrix = clr(counts)
        distances = np.zeros((matrix.shape[0], matrix.shape[0]))
        for index in range(matrix.shape[0]):
            distances[index] = np.linalg.norm(matrix - matrix[index], axis=1)
    except Exception as error:
        return {"available": False, "reason": f"distance failed: {type(error).__name__}: {error}"}

    rows = []
    seen: set[tuple[int, ...]] = set()
    for name, values in _candidates(context).items():
        # Two columns that split the samples the same way are one candidate, not two.
        partition = _partition(values)
        if partition in seen:
            continue
        seen.add(partition)
        # A candidate constant across samples carries no split to test.
        if len(set(values)) < 2:
            continue
        counts_by_level: dict[str, int] = {}
        for value in values:
            counts_by_level[value] = counts_by_level.get(value, 0) + 1
        if min(counts_by_level.values()) < 3:
            continue
        try:
            result = permanova(distances, values, permutations=PERMUTATIONS)
        except Exception:
            continue
        r2 = float(result.r_squared)
        rows.append({
            "candidate": name,
            "levels": len(counts_by_level),
            "r2": round(r2, 4),
            "p": round(float(result.p_value), 4),
            "smallest_level": min(counts_by_level.values()),
            "entanglement": round(_cramers_v(values, study_values), 3) if study_values else None,
            "is_study_column": bool(study_column and name == study_column),
        })

    rows.sort(key=lambda row: -row["r2"])
    unreported = [row for row in rows
                  if row["r2"] >= R2_THRESHOLD and not row["is_study_column"]]
    return {"available": True, "study_column": study_column, "candidates": rows,
            "unreported": unreported, "threshold_r2": R2_THRESHOLD}
