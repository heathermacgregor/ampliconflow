"""Tests for idempotent trimming and trim validation (qc.trim)."""

from __future__ import annotations

from pathlib import Path

from ampliconflow.qc import primers as primer_qc
from ampliconflow.qc import structure, trim

FIXTURES = Path(__file__).parent / "fixtures"
LUCAS = FIXTURES / "lucas_primers_SRR24061660_r1_200.fastq.gz"
FWD_SITE = "AGAGTTTGATCCTGGCTCAG"
CORE = "GACGAACGCTGGCGGCGTGCCTAATGC" + "A" * 44
ADAPTER = primer_qc.ADAPTERS["Nextera_Transposase"]


def write_fastq(path: Path, sequences: list[str]) -> Path:
    payload = "".join(
        f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n"
        for index, sequence in enumerate(sequences, start=1)
    )
    path.write_text(payload)
    return path


def test_bare_primer_is_removed() -> None:
    result = trim.trim_read(FWD_SITE + CORE)

    assert result.action == trim.TRIM_REMOVED
    assert result.removed_5 == len(FWD_SITE)
    assert result.sequence == CORE


def test_leader_is_trimmed_only_when_the_file_says_barcoded() -> None:
    barcoded = "ACGTACGTACGT" + "NN" + FWD_SITE + CORE

    conservative = trim.trim_read(barcoded, allow_leader=False)
    permissive = trim.trim_read(barcoded, allow_leader=True)

    assert conservative.action == trim.TRIM_UNCHANGED
    assert permissive.action == trim.TRIM_REMOVED
    assert permissive.removed_5 == 14 + len(FWD_SITE)
    assert permissive.sequence == CORE


def test_already_trimmed_read_is_returned_byte_for_byte() -> None:
    # CORE alone carries an internal conserved site, which must not be cut.
    assert trim.trim_read(CORE).action == trim.TRIM_UNCHANGED
    assert trim.trim_read(CORE).sequence == CORE


def test_adapter_read_through_is_cut() -> None:
    read = FWD_SITE + CORE + ADAPTER
    result = trim.trim_read(read)

    assert result.action == trim.TRIM_REMOVED
    assert result.removed_3 > 0
    assert ADAPTER not in result.sequence
    assert result.sequence == CORE


def test_trimming_the_lucas_control_validates(tmp_path: Path) -> None:
    """Item 4 control: primers are present, trimming removes them, validation agrees."""
    out = tmp_path / "lucas_trimmed.fastq.gz"
    stats = trim.trim_file(LUCAS, out)

    assert stats.reads == 200
    assert stats.trimmed >= 60
    validation = trim.validate_trimming(LUCAS, out)
    assert validation.state_before == "present"
    assert validation.length_shift > 0
    # A small share of reads is left alone by design when the layout is ambiguous.
    assert validation.residual_rate < 0.10
    assert validation.passed is True


def test_trimming_twice_changes_nothing(tmp_path: Path) -> None:
    once = tmp_path / "once.fastq.gz"
    twice = tmp_path / "twice.fastq.gz"
    trim.trim_file(LUCAS, once)
    stats = trim.trim_file(once, twice)

    assert stats.trimmed == 0
    assert stats.unchanged == stats.reads


def test_structure_reports_the_leader_for_a_barcoded_file(tmp_path: Path) -> None:
    barcoded = "ACGTACGTACGT" + "NN" + FWD_SITE + CORE
    path = write_fastq(
        tmp_path / "barcoded.fastq", [barcoded] * 3 + ["TTTTTTTTTTTT" + "NN" + FWD_SITE + CORE]
    )

    report = structure.structure_report(path)

    assert report.archetypes.get(structure.OFFSET_PRIMER) == 4
    assert report.interpretation is not None
    assert "barcoded library" in report.interpretation


def test_quality_tail_cuts_below_the_phred_floor() -> None:
    kept, kept_qualities, removed = trim.trim_quality_tail(
        "ACGTACGTAC", "IIIIIIII!!", min_quality=20
    )
    assert removed == 2
    assert kept == "ACGTACGT"
    assert kept_qualities == "IIIIIIII"


def test_quality_tail_caps_expected_errors() -> None:
    kept, _, removed = trim.trim_quality_tail("ACGTACGTAC", "IIIIIIII##", max_ee=1.0)
    assert removed >= 1
    assert len(kept) < 10


def test_trim_read_applies_quality_trimming_only_when_asked() -> None:
    read = CORE + "AC"  # no primer or adapter, so nothing to cut structurally
    qualities = "I" * len(CORE) + "##"

    plain = trim.trim_read(read, qualities=qualities)
    assert plain.action == trim.TRIM_UNCHANGED

    trimmed = trim.trim_read(read, qualities=qualities, max_ee=0.5)
    assert trimmed.removed_quality >= 1
    assert len(trimmed.sequence) < len(read)


def test_trim_file_records_quality_trimming(tmp_path) -> None:
    source = tmp_path / "reads.fastq"
    read = CORE + "AC"
    source.write_text(f"@r1\n{read}\n+\n{'I' * len(CORE)}##\n")
    stats = trim.trim_file(source, tmp_path / "out.fastq", max_ee=0.5)
    assert stats.max_ee == 0.5
    assert stats.quality_trimmed == 1
    assert stats.removed_quality_total >= 1
