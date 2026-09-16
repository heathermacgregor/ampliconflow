"""Read-level metrics: length distribution, GC, N content, base quality.

Origin: workflow_16s/src/workflow_16s/qc/primer_qc.py :: PrimerQC._get_length_distribution and
PrimerQC.validate_trimming (intent); qc/visualization (length plots) @ de25d93 (read-only).

Adopted:
- Read length as a first-class QC signal, including the before/after trimming idea.
- The length distribution replaces a single mean as the summary.

Adapted:
- One dnaio pass. Percentiles instead of a raw histogram, so the summary is small.
- Base quality is summarised in-process (mean Q, share of bases at or above Q30)
  instead of shelling out to FastQC per file.

Dropped:
- The FastQC subprocess wrapper. An engine can add it later without changing this API.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import dnaio

DEFAULT_MAX_READS = 10_000
PHRED_OFFSET = 33
Q30 = 30
# How far into a read the per-base quality profile reaches, and how finely the length
# distribution is binned for a QC figure. Both are small on purpose: they describe the reads,
# they are not the reads.
PER_BASE_CAP = 500
HISTOGRAM_BINS = 64


@dataclass(frozen=True)
class ReadStats:
    """Per-file read metrics."""

    path: str
    reads_examined: int
    length_min: int
    length_p10: float
    length_median: float
    length_mean: float
    length_p90: float
    length_max: int
    gc_rate: float
    n_rate: float
    mean_quality: float | None
    q30_rate: float | None
    # Mean quality per position, from the 5' end, up to PER_BASE_CAP positions. A truncation
    # length has to come from this, not from a constant (qc/filters.py).
    quality_profile: tuple[float, ...] = ()
    # The length distribution as (bin centre, count) pairs, for a figure.
    length_histogram: tuple[tuple[float, int], ...] = ()

    def length_in_range(self, low: int, high: int) -> bool:
        """Whether the median length sits inside a plausible amplicon range."""
        return low <= self.length_median <= high


def _percentile(ordered: list[int], fraction: float) -> float:
    if not ordered:
        return 0.0
    if len(ordered) == 1:
        return float(ordered[0])
    position = fraction * (len(ordered) - 1)
    lower = int(position)
    upper = min(lower + 1, len(ordered) - 1)
    weight = position - lower
    return ordered[lower] * (1 - weight) + ordered[upper] * weight


def read_stats(path: str | Path, *, max_reads: int = DEFAULT_MAX_READS) -> ReadStats:
    """Compute length, GC, N and quality metrics for a FASTQ file in one pass."""
    lengths: list[int] = []
    bases = 0
    gc = 0
    ambiguous = 0
    quality_total = 0
    quality_bases = 0
    q30_bases = 0
    position_totals = [0] * PER_BASE_CAP
    position_counts = [0] * PER_BASE_CAP

    with dnaio.open(str(path)) as handle:
        for record in handle:
            if len(lengths) >= max_reads:
                break
            sequence = record.sequence.upper()
            length = len(sequence)
            lengths.append(length)
            bases += length
            gc += sequence.count("G") + sequence.count("C")
            ambiguous += sequence.count("N")
            quality = record.qualities
            if quality:
                scores = [ord(char) - PHRED_OFFSET for char in quality]
                quality_total += sum(scores)
                quality_bases += len(scores)
                q30_bases += sum(1 for score in scores if score >= Q30)
                for position, score in enumerate(scores):
                    if position >= PER_BASE_CAP:
                        break
                    position_totals[position] += score
                    position_counts[position] += 1

    ordered = sorted(lengths)
    reads = len(lengths)
    return ReadStats(
        path=str(path),
        reads_examined=reads,
        length_min=ordered[0] if ordered else 0,
        length_p10=_percentile(ordered, 0.10),
        length_median=_percentile(ordered, 0.50),
        length_mean=(sum(ordered) / reads) if reads else 0.0,
        length_p90=_percentile(ordered, 0.90),
        length_max=ordered[-1] if ordered else 0,
        gc_rate=(gc / bases) if bases else 0.0,
        n_rate=(ambiguous / bases) if bases else 0.0,
        mean_quality=(quality_total / quality_bases) if quality_bases else None,
        q30_rate=(q30_bases / quality_bases) if quality_bases else None,
        quality_profile=tuple(
            (position_totals[position] / position_counts[position])
            for position in range(PER_BASE_CAP)
            if position_counts[position]
        ),
        length_histogram=_histogram(ordered),
    )


def _histogram(ordered: list[int]) -> tuple[tuple[float, int], ...]:
    """The length distribution as at most HISTOGRAM_BINS (centre, count) pairs."""
    if not ordered:
        return ()
    low, high = ordered[0], ordered[-1]
    if high == low:
        return ((float(low), len(ordered)),)
    width = (high - low) / HISTOGRAM_BINS
    counts: dict[int, int] = {}
    for length in ordered:
        bin_index = min(int((length - low) / width), HISTOGRAM_BINS - 1)
        counts[bin_index] = counts.get(bin_index, 0) + 1
    return tuple(
        (round(low + (index + 0.5) * width, 1), counts[index])
        for index in sorted(counts)
    )
