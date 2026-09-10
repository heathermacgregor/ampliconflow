"""Statistical fingerprints of sequencing chemistry in the reads themselves.

`qc.instrument` reads headers; this module reads reads. That matters because SRA and
ENA deliver files with rewritten headers, which destroys the instrument ID while the
sequence statistics survive.

What is actually measurable from sequences and their quality strings:

- Quality granularity. The number of distinct quality values and the most common ones.
  Two-channel SBS chemistry (NextSeq, NovaSeq, MiniSeq) reports a coarser, more binned
  quality spread than four-channel chemistry (MiSeq, HiSeq).
- 3' quality drop. Mean quality over the first and last ten bases. SBS chemistry
  degrades towards the end of the read, and the size of the drop tracks the kit.
- Poly-G artifact rate. Two-channel SBS instruments have no signal for one of the two
  colours, and that "no signal" state is called as G, so a run of G at the read ends is
  a chemistry signature of NextSeq, NovaSeq and MiniSeq.
- Length quantisation. Kits produce fixed read lengths (150, 250, 300). Tight clusters
  mean a short-read SBS instrument; a broad spread up to a few kilobases means
  long-read sequencing.
- Adapter chemistry. Nextera versus TruSeq read-through fingerprints library
  preparation rather than the instrument.
- Primer presence. Whether reads still carry primers at their ends says whether
  primers were trimmed, which is method information, not instrument information.

Stated limits: none of this identifies a specific instrument or serial number, and none
of it is a substitute for archive metadata (`instrument_platform`, `instrument_model`).
These are chemistry-class hints with confidence attached, and they are reported as
observations with the number behind them.

Origin: new. No legacy counterpart.
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import dnaio

from . import primers as primer_qc

DEFAULT_MAX_READS = 2_000
PHRED_OFFSET = 33
POLY_G = re.compile(r"G{4,}")
LONG_READ_LENGTH = 1_000
EDGE_BASES = 10


@dataclass(frozen=True)
class FingerprintReport:
    """Chemistry indicators measured from the reads."""

    path: str
    reads_examined: int
    median_length: float
    common_lengths: tuple[tuple[int, int], ...]
    distinct_quality_values: int
    common_qualities: tuple[tuple[int, int], ...]
    mean_q_start: float
    mean_q_end: float
    poly_g_rate: float
    adapter_hits: dict[str, float] = field(default_factory=dict)
    chemistry: str | None = None
    confidence: str = "none"
    evidence: tuple[str, ...] = ()

    @property
    def quality_drop(self) -> float:
        return self.mean_q_start - self.mean_q_end


def _median(ordered: list[int]) -> float:
    if not ordered:
        return 0.0
    middle = len(ordered) // 2
    if len(ordered) % 2:
        return float(ordered[middle])
    return (ordered[middle - 1] + ordered[middle]) / 2


def fingerprint(
    path: str | Path, *, max_reads: int = DEFAULT_MAX_READS, adapter_scan: bool = True
) -> FingerprintReport:
    """Measure chemistry indicators from a FASTQ file."""
    lengths: list[int] = []
    qualities: Counter[int] = Counter()
    start_total = 0
    end_total = 0
    start_bases = 0
    end_bases = 0
    poly_g_reads = 0

    with dnaio.open(str(path)) as handle:
        for record in handle:
            if len(lengths) >= max_reads:
                break
            sequence = record.sequence.upper()
            lengths.append(len(sequence))
            if POLY_G.search(sequence[-EDGE_BASES:]) or POLY_G.search(sequence[:EDGE_BASES]):
                poly_g_reads += 1
            quality = record.qualities
            if quality:
                scores = [ord(char) - PHRED_OFFSET for char in quality]
                qualities.update(scores)
                head = scores[:EDGE_BASES]
                tail = scores[-EDGE_BASES:]
                start_total += sum(head)
                start_bases += len(head)
                end_total += sum(tail)
                end_bases += len(tail)

    reads = len(lengths)
    ordered = sorted(lengths)
    common_lengths = tuple(Counter(lengths).most_common(3))
    median_length = _median(ordered)
    poly_g_rate = poly_g_reads / reads if reads else 0.0
    mean_q_start = start_total / start_bases if start_bases else 0.0
    mean_q_end = end_total / end_bases if end_bases else 0.0

    adapters: dict[str, float] = {}
    if adapter_scan and reads:
        adapters = primer_qc.check_fastq(path, max_reads=min(reads, 1_000)).contamination

    evidence: list[str] = [
        f"{reads} reads; median length {median_length:.0f}; common lengths {common_lengths}",
        f"mean Q first {EDGE_BASES} bases {mean_q_start:.1f}, last {EDGE_BASES} bases "
        f"{mean_q_end:.1f} (drop {mean_q_start - mean_q_end:.1f})",
        f"poly-G at read ends in {poly_g_rate:.1%} of reads",
        f"{len(qualities)} distinct quality values",
    ]

    chemistry: str | None = None
    confidence = "none"
    if median_length >= LONG_READ_LENGTH:
        chemistry = "long-read sequencing (Nanopore or PacBio class)"
        confidence = "medium"
    elif poly_g_rate >= 0.05:
        chemistry = "two-channel SBS (NextSeq/NovaSeq/MiniSeq class)"
        confidence = "medium"
    elif common_lengths and common_lengths[0][1] / reads >= 0.5:
        chemistry = "short-read SBS, fixed-length kit"
        confidence = "low"
    if chemistry is None:
        evidence.append("no chemistry signature stood out")
    else:
        evidence.append(f"chemistry hint: {chemistry} (confidence {confidence})")

    return FingerprintReport(
        path=str(path),
        reads_examined=reads,
        median_length=median_length,
        common_lengths=common_lengths,
        distinct_quality_values=len(qualities),
        common_qualities=tuple(qualities.most_common(3)),
        mean_q_start=mean_q_start,
        mean_q_end=mean_q_end,
        poly_g_rate=poly_g_rate,
        adapter_hits=adapters,
        chemistry=chemistry,
        confidence=confidence,
        evidence=tuple(evidence),
    )
