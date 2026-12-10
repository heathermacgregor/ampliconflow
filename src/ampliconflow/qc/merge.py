"""Overlap-based paired-end merging.

R1 and R2 describe the same amplicon from opposite ends, so R1 overlaps the reverse
complement of R2. Merging finds the largest overlap between the end of R1 and the start
of the reverse-complemented R2, then writes one read: R1, then the tail of R2 that R1
does not cover. A pair with no overlap above the minimum is left unmerged.

This is the operation the orientation checker gives advice about (`merge as paired-end`),
and the step the paired-merge control asserts a length against. It is pure Python on
`dnaio`, so it carries no external engine.

Decisions that matter:

- overlap is the longest suffix/prefix match within a mismatch budget. The budget is
  `min(max_mismatches, int(overlap * error_rate))`, so short overlaps cannot hide many
  mismatches.
- in the overlap, each base is taken from the read that scored it higher; a mismatch is
  resolved the same way. Quality is the higher of the two, not a sum, which keeps the
  scale a Phred score.
- the merge is rejected, not guessed, when no overlap meets the minimum. The pair count,
  the merged count and the overlap distribution are reported, so a bad run is visible.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import dnaio

from .primers import reverse_complement

DEFAULT_MIN_OVERLAP = 10
DEFAULT_MAX_MISMATCHES = 10
DEFAULT_ERROR_RATE = 0.10


@dataclass(frozen=True)
class MergedRead:
    """One merged read."""

    name: str
    sequence: str
    qualities: str
    overlap: int


def _mismatches(left: str, right: str) -> int:
    return sum(1 for a, b in zip(left, right, strict=True) if a != b)


def merge_pair(
    name: str,
    r1: str,
    q1: str,
    r2: str,
    q2: str,
    *,
    min_overlap: int = DEFAULT_MIN_OVERLAP,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    error_rate: float = DEFAULT_ERROR_RATE,
) -> MergedRead | None:
    """Merge one mate pair, or return None when they do not overlap enough."""
    forward = r1.upper()
    reverse = reverse_complement(r2.upper())
    reverse_qualities = q2[::-1]

    limit = min(len(forward), len(reverse))
    for overlap in range(limit, min_overlap - 1, -1):
        budget = min(max_mismatches, int(overlap * error_rate))
        if _mismatches(forward[len(forward) - overlap :], reverse[:overlap]) <= budget:
            break
    else:
        return None

    head_seq = forward[: len(forward) - overlap]
    head_qual = q1[: len(forward) - overlap]
    # In the overlap, keep the base with the higher Phred score.
    bases = []
    scores = []
    for index in range(overlap):
        left_base = forward[len(forward) - overlap + index]
        right_base = reverse[index]
        left_score = q1[len(forward) - overlap + index]
        right_score = reverse_qualities[index]
        if left_base == right_base or left_score >= right_score:
            bases.append(left_base)
            scores.append(left_score)
        else:
            bases.append(right_base)
            scores.append(right_score)
    tail_seq = reverse[overlap:]
    tail_qual = reverse_qualities[overlap:]

    return MergedRead(
        name=name,
        sequence=head_seq + "".join(bases) + tail_seq,
        qualities=head_qual + "".join(scores) + tail_qual,
        overlap=overlap,
    )


@dataclass(frozen=True)
class MergeStats:
    """What happened across a mate pair of files."""

    source_r1: str
    source_r2: str
    destination: str
    pairs: int
    merged: int
    unmerged: int
    merged_rate: float
    length_min: int
    length_median: float
    length_mean: float
    length_max: int
    mean_overlap: float


def _median(ordered: list[int]) -> float:
    if not ordered:
        return 0.0
    middle = len(ordered) // 2
    if len(ordered) % 2:
        return float(ordered[middle])
    return (ordered[middle - 1] + ordered[middle]) / 2


def _mate_key(name: str) -> str:
    """Read name with the mate marker removed, for pairing the two files.

    Headers can carry the mate as `/1` and `/2`, as `.1` and `.2`, or in a comment, and
    the leading token can be followed by more header text. Only the leading token matters
    for pairing, and its trailing mate marker is dropped so the two files compare equal.
    """
    core = name.split()[0]
    for suffix in ("/1", "/2", ".1", ".2"):
        if core.endswith(suffix):
            return core[: -len(suffix)]
    return core


def merge_file(
    r1_path: str | Path,
    r2_path: str | Path,
    destination: str | Path,
    *,
    min_overlap: int = DEFAULT_MIN_OVERLAP,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    error_rate: float = DEFAULT_ERROR_RATE,
    write_max_reads: int | None = None,
) -> MergeStats:
    """Merge a pair of mate files into one, counting what happened.

    `write_max_reads` bounds the output; `None` merges every pair.
    """
    lengths: list[int] = []
    overlaps: list[int] = []
    pairs = 0

    with (
        dnaio.open(str(r1_path)) as first,
        dnaio.open(str(r2_path)) as second,
        dnaio.open(str(destination), mode="w",
                   compresslevel=1 if str(destination).endswith(".gz") else None) as out,
    ):
        for record1, record2 in zip(first, second, strict=False):
            if write_max_reads is not None and pairs >= write_max_reads:
                break
            pairs += 1
            if _mate_key(record1.name) != _mate_key(record2.name):
                raise ValueError(
                    f"mates are out of sync: {record1.name!r} vs {record2.name!r} "
                    "(pass two files of the same run, in mate order)"
                )
            merged = merge_pair(
                _mate_key(record1.name),
                record1.sequence,
                record1.qualities,
                record2.sequence,
                record2.qualities,
                min_overlap=min_overlap,
                max_mismatches=max_mismatches,
                error_rate=error_rate,
            )
            if merged is None:
                continue
            lengths.append(len(merged.sequence))
            overlaps.append(merged.overlap)
            out.write(dnaio.SequenceRecord(merged.name, merged.sequence, merged.qualities))

    merged_total = len(lengths)
    return MergeStats(
        source_r1=str(r1_path),
        source_r2=str(r2_path),
        destination=str(destination),
        pairs=pairs,
        merged=merged_total,
        unmerged=pairs - merged_total,
        merged_rate=(merged_total / pairs) if pairs else 0.0,
        length_min=min(lengths) if lengths else 0,
        length_median=_median(sorted(lengths)),
        length_mean=(sum(lengths) / merged_total) if merged_total else 0.0,
        length_max=max(lengths) if lengths else 0,
        mean_overlap=(sum(overlaps) / merged_total) if merged_total else 0.0,
    )
