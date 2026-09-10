"""Tests for orientation and merge sanity (qc.orientation)."""

from __future__ import annotations

from pathlib import Path

from ampliconflow.qc import orientation
from ampliconflow.qc import primers as primer_qc
from ampliconflow.qc.primer_data import get as get_primer
from ampliconflow.qc.primers import IUPAC_ALLOWED

FWD_SITE = "AGAGTTTGATCCTGGCTCAG"
CORE = "GACGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAACGAGAAAGCCCTTCGGGGTGAGTAAAGTGC"
RANDOM = "TTGGCACCTAGCTACGATCGGATTCAGGCATCGATCGGATACGCATGCATCGTAGCTAGCTAGCATCG"


def concrete(primer_name: str) -> str:
    primer = get_primer(primer_name)
    assert primer is not None
    return "".join(IUPAC_ALLOWED[base][0] for base in primer.seq.upper())


REVERSE_SITE = primer_qc.reverse_complement(concrete("806R"))
AMPLICON = FWD_SITE + CORE + REVERSE_SITE
# Concatenated mates carry two amplicons, so both primers still sit at a read end
# (forward at 5', reverse at 3') and a second pair of sites sits in the middle.
TWO_AMPLICONS = AMPLICON + FWD_SITE + CORE + REVERSE_SITE


def write_fastq(path: Path, sequences: list[str]) -> Path:
    payload = "".join(
        f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n"
        for index, sequence in enumerate(sequences, start=1)
    )
    path.write_text(payload)
    return path


def test_normal_amplicon_read_is_forward_with_a_reverse_site() -> None:
    call = orientation.classify_read(AMPLICON)

    assert call.label == orientation.FORWARD
    assert call.forward_5 is True
    assert call.reverse_3 is True
    assert call.concatenated_like is False


def test_reverse_oriented_read_is_detected() -> None:
    # RANDOM is used as the insert because CORE itself contains a conserved primer site.
    call = orientation.classify_read(REVERSE_SITE + RANDOM)

    assert call.label == orientation.REVERSE
    assert call.reverse_5 is True


def test_concatenated_mates_leave_a_signature() -> None:
    call = orientation.classify_read(TWO_AMPLICONS)

    assert call.label == orientation.CONCATENATED
    assert call.concatenated_like is True
    assert call.internal_reverse_tail >= 50


def test_clean_random_reads_carry_no_orientation() -> None:
    assert orientation.classify_read(RANDOM).label == orientation.NONE


def test_report_advises_against_merging_reads_that_already_hold_both_primers(
    tmp_path: Path,
) -> None:
    report = orientation.orientation_report(write_fastq(tmp_path / "merged.fastq", [AMPLICON] * 5))

    assert report.dominant == orientation.FORWARD
    assert report.reverse_3_rate == 1.0
    assert "do not merge again" in report.merge_advice


def test_report_flags_concatenated_files(tmp_path: Path) -> None:
    report = orientation.orientation_report(
        write_fastq(tmp_path / "concat.fastq", [TWO_AMPLICONS] * 5)
    )

    assert report.concatenated_rate == 1.0
    assert "do not merge" in report.merge_advice


def test_report_ignores_a_conserved_internal_site(tmp_path: Path) -> None:
    """A lone internal reverse site is not a junction when the library never anchors
    that primer elsewhere: it is a conserved-region look-alike, not a mate junction.
    This is the false positive that flagged real V3-V4 pairs as concatenated."""
    report = orientation.orientation_report(
        write_fastq(tmp_path / "lookalike.fastq", [FWD_SITE + CORE + REVERSE_SITE + CORE] * 5)
    )

    assert report.concatenated_rate == 0.0


def test_report_advises_merging_a_single_mate(tmp_path: Path) -> None:
    report = orientation.orientation_report(
        write_fastq(tmp_path / "mate.fastq", [FWD_SITE + CORE] * 5)
    )

    assert report.dominant == orientation.FORWARD
    assert report.reverse_3_rate == 0.0
    assert "merge as paired-end" in report.merge_advice
