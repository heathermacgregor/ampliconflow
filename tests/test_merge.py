"""Tests for overlap-based paired-end merging (qc.merge)."""

from __future__ import annotations

from pathlib import Path

import pytest

from ampliconflow.qc import merge
from ampliconflow.qc.primers import reverse_complement

# A 36 bp amplicon read from both ends: R1 covers the first 24 bp, R2 (as sequenced)
# is the reverse complement of the last 24 bp, so they overlap by 12 bp.
AMPLICON = "ACGTACGTACGTACGTACGTGGGGCCCCAAAATTTT"
R1 = AMPLICON[:24]
REVERSE_READ = reverse_complement(AMPLICON[12:])
OTHER = "TTTTTTTTTTGGGGGGGGGG"


def write_fastq(path: Path, records: list[tuple[str, str]]) -> Path:
    path.write_text(
        "".join(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n" for name, seq in records)
    )
    return path


def test_overlapping_pair_merges_to_the_amplicon() -> None:
    merged = merge.merge_pair("r1", R1, "I" * len(R1), REVERSE_READ, "I" * len(REVERSE_READ))

    assert merged is not None
    assert merged.sequence == AMPLICON
    assert merged.overlap == 12
    assert len(merged.qualities) == len(merged.sequence)


def test_non_overlapping_pair_is_not_merged() -> None:
    assert merge.merge_pair("r1", R1, "I" * len(R1), OTHER, "I" * len(OTHER)) is None


def test_overlap_keeps_the_higher_quality_base_on_a_mismatch() -> None:
    # rc2 and R1 agree except at the last overlap base; give R2 the stronger call there.
    left = "AAAAAAAA" + "CCCCCCCC"
    rc2 = "CCCCCCCA" + "TTTTTTTT"
    right = reverse_complement(rc2)
    left_qual = "I" * len(left)  # Q40
    # Qualities are read with R2, so the disagreeing rc2 base (index 7) sits at index 8 here.
    right_qual = "I" * 8 + "J" + "I" * 7  # Q41 at the disagreeing base

    merged = merge.merge_pair(
        "r1",
        left,
        left_qual,
        right,
        right_qual,
        min_overlap=8,
        max_mismatches=1,
        error_rate=1.0,
    )

    assert merged is not None
    assert merged.overlap == 8
    assert merged.sequence == "AAAAAAAA" + "CCCCCCCA" + "TTTTTTTT"
    assert merged.qualities[8 + 7] == "J"  # the stronger quality is kept


def test_merge_file_counts_merged_and_unmerged(tmp_path: Path) -> None:
    first = write_fastq(tmp_path / "r1.fastq", [("read1", R1), ("read2", R1)])
    second = write_fastq(
        tmp_path / "r2.fastq", [("read1", REVERSE_READ), ("read2", OTHER)]
    )

    stats = merge.merge_file(first, second, tmp_path / "merged.fastq")

    assert stats.pairs == 2
    assert stats.merged == 1
    assert stats.unmerged == 1
    assert stats.merged_rate == 0.5
    assert stats.length_median == len(AMPLICON)


def test_merge_file_rejects_out_of_sync_mates(tmp_path: Path) -> None:
    first = write_fastq(tmp_path / "r1.fastq", [("read1", R1)])
    second = write_fastq(tmp_path / "r2.fastq", [("read9", REVERSE_READ)])

    with pytest.raises(ValueError, match="out of sync"):
        merge.merge_file(first, second, tmp_path / "merged.fastq")
