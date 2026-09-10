"""Primer checker: IUPAC-aware detection of known primers in FASTQ reads.

Origin: workflow_16s/src/workflow_16s/qc/primer_qc.py :: PrimerQC @ de25d93 (read-only).

Adopted:
- IUPAC-aware matching of a primer set against reads.
- 5' and 3' window scanning, and reverse-complement orientation detection.
- Adapter and PhiX contamination frequencies.

Adapted:
- One bounded-mismatch matcher in pure Python, with a block-anchor prefilter,
  instead of one cutadapt subprocess per primer (see docs: `ampflow qc` reports
  the same signal without shelling out).
- One reverse complement per read, not one per read per primer.
- dnaio for FASTQ reading instead of Biopython SeqIO.
- Explicit, user-settable thresholds (window, max mismatches, max reads).

Dropped:
- The HTML report generator (was a CSV writer under an `.html` name).
- The pandas frame and the per-primer cutadapt subprocess path. A cutadapt
  engine can wrap this module later without changing the API.

Matching rule: a read matches a primer if the primer occurs within the searched
window with at most `max_mismatches` substitutions. IUPAC codes in the primer
match any of their allowed bases. The block-anchor prefilter splits the primer
into `max_mismatches + 1` blocks; at most `max_mismatches` of them can contain a
substitution, so at least one block must match exactly. Only blocks that are
fully unambiguous are used as anchors, which keeps the filter exact.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import dnaio

from .primer_data import Primer
from .primer_data import primers as snapshot_primers

DEFAULT_WINDOW = 100
DEFAULT_MAX_MISMATCHES = 2
DEFAULT_MAX_READS = 10_000
DEFAULT_ANCHOR_MIN = 6

ENDS = ("5prime", "3prime")

# IUPAC nucleotide codes to the bases they allow.
IUPAC_ALLOWED: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

# Adopted from PrimerQC.ILLUMINA_ADAPTERS and PrimerQC.PHIX_SEQUENCE.
ADAPTERS: dict[str, str] = {
    "TruSeq_Universal": "AGATCGGAAGAGC",
    "Nextera_Transposase": "CTGTCTCTTATACACATCT",
}
PHIX_SEQUENCE = "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCT"

_COMPLEMENT = str.maketrans(
    "ACGTUNRYSWKMBDHVacgtunryswkmbdhv",
    "TGCAANYRSWMKVHDBTGCAANYRSWMKVHDB",
)


def reverse_complement(sequence: str) -> str:
    """Reverse complement, IUPAC-aware."""
    return sequence.translate(_COMPLEMENT)[::-1]


def _allowed(sequence: str) -> tuple[frozenset[str], ...]:
    return tuple(frozenset(IUPAC_ALLOWED.get(base, "ACGT")) for base in sequence.upper())


def _anchor(block: Sequence[frozenset[str]], min_length: int) -> str | None:
    """Exact string for a block, or None if it is ambiguous or too short."""
    if len(block) < min_length:
        return None
    bases = []
    for allowed in block:
        if len(allowed) != 1:
            return None
        bases.append(next(iter(allowed)))
    return "".join(bases)


@dataclass(frozen=True)
class _Pattern:
    name: str
    orientation: str  # "forward" or "reverse"
    allowed: tuple[frozenset[str], ...]
    anchors: tuple[str, ...]


def _patterns(primer_set: Iterable[Primer], max_mismatches: int) -> tuple[_Pattern, ...]:
    blocks = max(1, max_mismatches + 1)
    patterns: list[_Pattern] = []
    for primer in primer_set:
        sequence = primer.seq.upper()
        for orientation, text in (("forward", sequence), ("reverse", reverse_complement(sequence))):
            allowed = _allowed(text)
            size = max(1, len(allowed) // blocks)
            anchors = []
            for start in range(0, len(allowed), size):
                anchor = _anchor(allowed[start : start + size], DEFAULT_ANCHOR_MIN)
                if anchor:
                    anchors.append(anchor)
            patterns.append(_Pattern(primer.name, orientation, allowed, tuple(anchors)))
    return tuple(patterns)


class PatternIndex:
    """Anchor index over patterns, for cheap candidate lookup per window."""

    def __init__(self, patterns: Sequence[_Pattern], k: int = DEFAULT_ANCHOR_MIN):
        self.k = k
        self._by_anchor: dict[str, list[_Pattern]] = {}
        self._unanchored: list[_Pattern] = []
        for pattern in patterns:
            if pattern.anchors:
                for anchor in pattern.anchors:
                    self._by_anchor.setdefault(anchor, []).append(pattern)
            else:
                self._unanchored.append(pattern)

    def candidates(self, window: str) -> list[_Pattern]:
        seen: set[int] = set()
        found: list[_Pattern] = []
        for position in range(len(window) - self.k + 1):
            for pattern in self._by_anchor.get(window[position : position + self.k], ()):
                key = id(pattern)
                if key not in seen:
                    seen.add(key)
                    found.append(pattern)
        found.extend(pattern for pattern in self._unanchored if id(pattern) not in seen)
        return found


def match(pattern: _Pattern, text: str, max_mismatches: int) -> tuple[int, int] | None:
    """Best (offset, mismatches) for pattern in text, or None if none within budget."""
    length = len(pattern.allowed)
    if length == 0 or len(text) < length:
        return None
    best: tuple[int, int] | None = None
    for offset in range(len(text) - length + 1):
        mismatches = 0
        for allowed, base in zip(pattern.allowed, text[offset : offset + length], strict=True):
            if base not in allowed:
                mismatches += 1
                if mismatches > max_mismatches:
                    break
        if mismatches <= max_mismatches:
            if mismatches == 0:
                return (offset, 0)
            if best is None or mismatches < best[1]:
                best = (offset, mismatches)
    return best


@dataclass(frozen=True)
class PrimerHit:
    """One primer occurrence in one read."""

    name: str
    orientation: str
    end: str
    offset: int
    mismatches: int


def scan_read(
    sequence: str,
    index: PatternIndex,
    *,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    ends: Sequence[str] = ENDS,
) -> list[PrimerHit]:
    """Scan a read for primer hits at the requested ends."""
    text = sequence.upper()
    hits: list[PrimerHit] = []
    for end in ends:
        fragment = text[:window] if end == "5prime" else text[-window:]
        if not fragment:
            continue
        for pattern in index.candidates(fragment):
            found = match(pattern, fragment, max_mismatches)
            if found is not None:
                hits.append(PrimerHit(pattern.name, pattern.orientation, end, found[0], found[1]))
    return hits


@dataclass(frozen=True)
class PrimerStat:
    name: str
    direction: str
    reads_hit: int
    rate: float
    mean_mismatches: float


@dataclass(frozen=True)
class PrimerReport:
    """Per-file primer detection summary."""

    path: str
    reads_examined: int
    window: int
    max_mismatches: int
    stats: tuple[PrimerStat, ...]
    contamination: dict[str, float] = field(default_factory=dict)

    def detected(self, min_rate: float = 0.5) -> tuple[PrimerStat, ...]:
        """Primers present in at least `min_rate` of the examined reads."""
        return tuple(stat for stat in self.stats if stat.rate >= min_rate)

    @property
    def primer_names(self) -> tuple[str, ...]:
        return tuple(stat.name for stat in self.stats)


def _contamination_frequencies(sequences: Sequence[str]) -> dict[str, float]:
    if not sequences:
        return {name: 0.0 for name in (*ADAPTERS, "PhiX")}
    hits = {name: 0 for name in ADAPTERS}
    hits["PhiX"] = 0
    for sequence in sequences:
        text = sequence.upper()
        reverse = reverse_complement(text)
        for name, adapter in ADAPTERS.items():
            if adapter in text or adapter in reverse:
                hits[name] += 1
        if PHIX_SEQUENCE in text or PHIX_SEQUENCE in reverse:
            hits["PhiX"] += 1
    total = len(sequences)
    return {name: count / total for name, count in hits.items()}


def check_fastq(
    path: str | Path,
    *,
    primer_set: Sequence[Primer] | None = None,
    max_reads: int = DEFAULT_MAX_READS,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    contamination: bool = True,
) -> PrimerReport:
    """Scan a FASTQ file (plain or gzipped) and report primer detection rates."""
    chosen = tuple(primer_set) if primer_set is not None else snapshot_primers()
    index = PatternIndex(_patterns(chosen, max_mismatches))

    reads = 0
    counts: dict[str, int] = {}
    mismatch_total: dict[str, int] = {}
    sampled: list[str] = []

    with dnaio.open(str(path)) as handle:
        for record in handle:
            if reads >= max_reads:
                break
            sequence = record.sequence
            reads += 1
            if contamination:
                sampled.append(sequence)
            best: dict[str, int] = {}
            for hit in scan_read(sequence, index, window=window, max_mismatches=max_mismatches):
                current = best.get(hit.name)
                if current is None or hit.mismatches < current:
                    best[hit.name] = hit.mismatches
            for name, mismatches in best.items():
                counts[name] = counts.get(name, 0) + 1
                mismatch_total[name] = mismatch_total.get(name, 0) + mismatches

    directions = {primer.name.upper(): (primer.direction or "unknown") for primer in chosen}
    stats = tuple(
        PrimerStat(
            name=name,
            direction=directions.get(name.upper(), "unknown"),
            reads_hit=count,
            rate=count / reads if reads else 0.0,
            mean_mismatches=mismatch_total[name] / count if count else 0.0,
        )
        for name, count in sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    )

    return PrimerReport(
        path=str(path),
        reads_examined=reads,
        window=window,
        max_mismatches=max_mismatches,
        stats=stats,
        contamination=_contamination_frequencies(sampled) if contamination else {},
    )


def scan_sequence(
    sequence: str,
    *,
    primer_set: Sequence[Primer] | None = None,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    ends: Sequence[str] = ENDS,
) -> list[PrimerHit]:
    """Scan one sequence with a primer set, building the index internally."""
    chosen = tuple(primer_set) if primer_set is not None else snapshot_primers()
    index = PatternIndex(_patterns(chosen, max_mismatches))
    return scan_read(sequence, index, window=window, max_mismatches=max_mismatches, ends=ends)


def detect_primers(
    sequence: str,
    *,
    primer_set: Sequence[Primer] | None = None,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
) -> list[str]:
    """Names of known primers detected in a sequence (convenience wrapper)."""
    hits = scan_sequence(
        sequence, primer_set=primer_set, window=window, max_mismatches=max_mismatches
    )
    ordered: list[str] = []
    for hit in hits:
        if hit.name not in ordered:
            ordered.append(hit.name)
    return ordered
