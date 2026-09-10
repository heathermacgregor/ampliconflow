"""Read orientation and merge sanity: which end carries which primer.

Real files are not all normal amplicon reads in the expected direction. A file can hold
the reverse mate, reads in the opposite orientation, reads that already contain both
primers, or two amplicons stitched into one read. That last case is not hypothetical: a
LUCAS run had R1 and R2 concatenated into a single file, so every read carried two
amplicons and the pipeline clustered them as novel sequences.

This module classifies each read's orientation, reports the composition, and gives merge
advice. The advice is a heuristic with its reason attached, never a silent action:

- reads already contain both primers in normal positions: they look merged, so merging
  again would corrupt them;
- forward primer at 5' but no reverse site at 3': this looks like one mate of a pair, so
  merge with its mate;
- reverse primer at 5' instead: this looks like the reverse mate, so pair it correctly;
- a reverse site in the middle with a long tail after it: concatenated mates or a hybrid
  amplicon, so do not merge blind.

Origin: new. Motivated by the LUCAS failure; the legacy pipeline merged without checking.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import dnaio

from . import primers as primer_qc

DEFAULT_MAX_READS = 2_000
DEFAULT_MIN_TAIL = 50
FORWARD = "forward"
REVERSE = "reverse"
BOTH_ENDS = "both_end_primers"
NONE = "none"
CONCATENATED = "concatenated"


@dataclass(frozen=True)
class Orientation:
    """Orientation call for one read."""

    label: str
    forward_5: bool
    reverse_5: bool
    forward_3: bool
    reverse_3: bool
    internal_reverse_tail: int

    @property
    def concatenated_like(self) -> bool:
        return self.internal_reverse_tail >= DEFAULT_MIN_TAIL


def classify_read(
    sequence: str,
    *,
    leader_max: int = primer_qc.DEFAULT_ANCHOR_TOLERANCE,
    max_mismatches: int = primer_qc.DEFAULT_MAX_MISMATCHES,
    error_rate: float = primer_qc.DEFAULT_ERROR_RATE,
) -> Orientation:
    """Classify one read's orientation and detect a concatenated-mate signature."""
    text = sequence.upper()
    if not text:
        return Orientation(NONE, False, False, False, False, 0)

    hits = primer_qc.scan_sequence(
        text,
        window=max(100, leader_max * 2),
        max_mismatches=max_mismatches,
        error_rate=error_rate,
        anchor_tolerance=leader_max,
        ends=("5prime", "3prime", "any"),
    )
    forward_5 = any(hit.orientation == "forward" and hit.end == "5prime" for hit in hits)
    reverse_5 = any(hit.orientation == "reverse" and hit.end == "5prime" for hit in hits)
    forward_3 = any(hit.orientation == "forward" and hit.end == "3prime" for hit in hits)
    reverse_3 = any(hit.orientation == "reverse" and hit.end == "3prime" for hit in hits)

    tail = 0
    for hit in hits:
        if hit.end != "any":
            continue
        if hit.offset <= leader_max or hit.offset >= len(text) - leader_max:
            continue
        if hit.orientation == "reverse":
            tail = max(tail, len(text) - hit.offset)

    if tail >= DEFAULT_MIN_TAIL:
        label = CONCATENATED
    elif forward_5 and reverse_5:
        label = BOTH_ENDS
    elif forward_5:
        label = FORWARD
    elif reverse_5:
        label = REVERSE
    else:
        label = NONE

    return Orientation(label, forward_5, reverse_5, forward_3, reverse_3, tail)


@dataclass(frozen=True)
class OrientationReport:
    """File-level orientation composition and merge advice."""

    path: str
    reads_examined: int
    counts: dict[str, int]
    reverse_3_rate: float
    concatenated_rate: float
    dominant: str
    merge_advice: str
    evidence: tuple[str, ...]


def orientation_report(
    path: str | Path, *, max_reads: int = DEFAULT_MAX_READS
) -> OrientationReport:
    """Classify orientations across a FASTQ file."""
    counts: Counter[str] = Counter()
    reverse_3 = 0
    reads = 0

    with dnaio.open(str(path)) as handle:
        for record in handle:
            if reads >= max_reads:
                break
            reads += 1
            call = classify_read(record.sequence)
            counts[call.label] += 1
            if call.reverse_3:
                reverse_3 += 1

    total = reads or 1
    dominant = counts.most_common(1)[0][0] if counts else NONE
    reverse_3_rate = reverse_3 / total
    concatenated_rate = counts[CONCATENATED] / total

    if concatenated_rate >= 0.10:
        advice = (
            "do not merge: reads look like concatenated mates or hybrid amplicons "
            f"({concatenated_rate:.0%})"
        )
    elif dominant == FORWARD and reverse_3_rate >= 0.50:
        advice = "reads already contain both primers, so they look merged; do not merge again"
    elif dominant == FORWARD:
        advice = "merge as paired-end: this looks like one mate of a pair"
    elif dominant == REVERSE:
        advice = "this looks like the reverse mate; pair it with its mate before merging"
    else:
        advice = "orientation unclear; inspect before merging"

    composition = ", ".join(f"{name} {count / total:.0%}" for name, count in counts.most_common())
    evidence = (
        f"{reads} reads; orientation: {composition}",
        f"reverse primer at the 3' end in {reverse_3_rate:.1%} of reads",
        f"concatenated-mate signature in {concatenated_rate:.1%} of reads",
        f"merge advice: {advice}",
    )
    return OrientationReport(
        path=str(path),
        reads_examined=reads,
        counts=dict(counts.most_common()),
        reverse_3_rate=reverse_3_rate,
        concatenated_rate=concatenated_rate,
        dominant=dominant,
        merge_advice=advice,
        evidence=evidence,
    )
