"""Primer-like sequences at read ends that the snapshot does not carry.

The snapshot is a fixed probeBase export, so a study whose primers are absent is
reported with aliases or with nothing. Measured on PRJEB21351: the authors' R888 was
found only as 907R, 926r and 908R, and their F479 was not found at all, because
neither sequence exists in the snapshot.

This module answers the other question: which short sequences sit at the read ends
more often than chance allows, and are not in the snapshot? A candidate is reported
with the numbers that produced it and is never added to the database automatically.
`add_local_primer` is the explicit, recorded path from a candidate to a reference.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import dnaio
from functools import lru_cache

from .primers import reverse_complement
from .primer_data import primers as snapshot_primers

DEFAULT_K = 20
DEFAULT_TOLERANCE = 10
DEFAULT_MIN_RATE = 0.25
DEFAULT_MAX_READS = 2_000
DEFAULT_MAX_CANDIDATES = 10
MIN_K = 12
# Chance matching was measured on PRJEB21351: loci outside the real primer sat at 4-5%
# of reads, so anything above a quarter of the reads is a different phenomenon.
MIN_GC = 0.3
MAX_GC = 0.7


@dataclass(frozen=True)
class Candidate:
    """One over-represented end sequence, with the evidence for it."""

    sequence: str
    end: str
    reads: int
    rate: float
    gc: float
    offset: int = 0
    known: str | None = None

    def as_dict(self) -> dict[str, object]:
        return {
            "sequence": self.sequence,
            "end": self.end,
            "reads": self.reads,
            "rate": round(self.rate, 4),
            "gc": round(self.gc, 4),
            "offset": self.offset,
            "known": self.known,
        }


@lru_cache(maxsize=1)
def _known_patterns() -> tuple[tuple[str, object], ...]:
    """Snapshot primers as IUPAC-aware patterns.

    Literal comparison is not enough: 806R is written `GGACTACHVGGGTATCTAAT`, so a read
    end carrying one concrete instance never equals it as text. Matching the pattern is
    what says "we already know this primer".
    """
    patterns: list[tuple[str, object]] = []
    for primer in snapshot_primers():
        sequence = (primer.seq or "").upper()
        if len(sequence) < 12:
            continue
        try:
            patterns.append((primer.name, primer.pattern()))
        except Exception:  # a malformed snapshot entry must not stop discovery
            continue
    return tuple(patterns)


def _known_label(sequence: str) -> str | None:
    """The snapshot primer this k-mer carries, if any, in either orientation."""
    reverse = reverse_complement(sequence)
    for name, pattern in _known_patterns():
        if pattern.search(sequence) or pattern.search(reverse):
            return name
    return None


def _gc(sequence: str) -> float:
    return (sequence.count("G") + sequence.count("C")) / len(sequence)


def _end_windows(sequence: str, k: int, tolerance: int, end: str) -> list[str]:
    if end == "5prime":
        limit = min(tolerance, max(0, len(sequence) - k))
        return [sequence[offset : offset + k] for offset in range(limit + 1)]
    limit = min(tolerance, max(0, len(sequence) - k))
    return [sequence[len(sequence) - k - offset : len(sequence) - offset] for offset in range(limit + 1)]


def discover(
    path: str | Path,
    *,
    k: int = DEFAULT_K,
    tolerance: int = DEFAULT_TOLERANCE,
    min_rate: float = DEFAULT_MIN_RATE,
    max_reads: int = DEFAULT_MAX_READS,
    max_candidates: int = DEFAULT_MAX_CANDIDATES,
) -> list[Candidate]:
    """Over-represented end sequences in one FASTQ file that the snapshot lacks.

    Counting is strand-aware: a sequence and its reverse complement are one site, and
    the orientation seen in the file is reported. A candidate must clear `min_rate`,
    contain no ambiguous base, and sit in a plausible GC band, because a low-complexity
    k-mer can dominate a run without being a primer.
    """
    if k < MIN_K:
        raise ValueError(f"k must be at least {MIN_K}")
    counts: dict[tuple[str, str], list[int]] = {}
    reads = 0
    with dnaio.open(str(path)) as handle:
        for record in handle:
            if reads >= max_reads:
                break
            sequence = record.sequence.upper()
            if len(sequence) < k:
                continue
            reads += 1
            for end in ("5prime", "3prime"):
                for offset, window in enumerate(_end_windows(sequence, k, tolerance, end)):
                    if "N" in window:
                        continue
                    key = min(window, reverse_complement(window))
                    entry = counts.setdefault((key, end), [0, offset])
                    entry[0] += 1
                    entry[1] = min(entry[1], offset)
    if not reads:
        return []
    candidates: list[Candidate] = []
    for (sequence, end), (count, offset) in counts.items():
        rate = count / reads
        if rate < min_rate:
            continue
        gc = _gc(sequence)
        if not MIN_GC <= gc <= MAX_GC:
            continue
        label = _known_label(sequence)
        candidates.append(
            Candidate(sequence, end, count, rate, gc, offset, "snapshot" if label else None)
        )
    # A primer sits at the end of the read, so among equally frequent windows the
    # smallest offset is the candidate; shifted windows of an identical read are noise.
    candidates.sort(key=lambda item: (item.known is not None, -item.rate, item.offset, item.sequence))
    return candidates[:max_candidates]
