"""Tests for the primer-independent 16S signature (qc.identity)."""

from __future__ import annotations

from pathlib import Path

import pytest

from ampliconflow.qc import identity
from ampliconflow.qc import primers as primer_qc
from ampliconflow.qc.primer_data import get as get_primer
from ampliconflow.qc.primers import IUPAC_ALLOWED

FWD_SITE = "AGAGTTTGATCCTGGCTCAG"
CORE = "GACGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAACGAGAAAGCCCTTCGGGGTGAGTAAAGTGC"
RANDOM = "TTGGCACCTAGCTACGATCGGATTCAGGCATCGATCGGATACGCATGCATCGTAGCTAGCTAGCATCG"


def write_fastq(path: Path, sequences: list[str]) -> Path:
    payload = "".join(
        f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n"
        for index, sequence in enumerate(sequences, start=1)
    )
    path.write_text(payload)
    return path


def concrete(primer_name: str) -> str:
    primer = get_primer(primer_name)
    assert primer is not None
    return "".join(IUPAC_ALLOWED[base][0] for base in primer.seq.upper())


def test_conserved_motifs_come_from_the_snapshot() -> None:
    motifs = identity.conserved_motifs()

    assert len(motifs) >= 5
    labels = [label for label, _ in motifs]
    # Labels are E. coli coordinate spans inside the conserved windows.
    assert any(label.startswith("515") for label in labels)
    assert len({sequence for _, sequence in motifs}) == len(motifs)


def test_signature_sees_a_trimmed_16s_read(tmp_path: Path) -> None:
    # A 16S read with the conserved 515-533 stretch inside it and no primer at the ends.
    read = "T" * 30 + concrete("U515F") + "A" * 40
    report = identity.signature_report(
        write_fastq(tmp_path / "trimmed.fastq", [read]), min_motifs=1
    )

    assert report.reads_examined == 1
    assert report.reads_with_signature == 1
    assert report.rate == 1.0
    assert report.call == "16S"


def test_auto_uses_the_signature_when_primers_are_trimmed(tmp_path: Path) -> None:
    read = "T" * 30 + concrete("U515F") + "A" * 40
    path = write_fastq(tmp_path / "trimmed.fastq", [read] * 5)

    primer_report = primer_qc.check_fastq(path)
    signature = identity.signature_report(path, min_motifs=1)
    call = identity.identity_call(primer_report=primer_report, signature=signature, method="auto")

    assert primer_report.primer_state == "trimmed"
    assert call.method == "signature"
    assert call.call == "16S"


def test_auto_uses_primers_when_present(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "whole.fastq", [FWD_SITE + CORE] * 5)

    primer_report = primer_qc.check_fastq(path)
    signature = identity.signature_report(path)
    call = identity.identity_call(primer_report=primer_report, signature=signature, method="auto")

    assert primer_report.primer_state == "present"
    assert call.method == "primer"
    assert call.call == "16S"


def test_auto_falls_back_to_the_signature_when_the_primer_rate_is_low(tmp_path: Path) -> None:
    # One read in ten carries an anchored primer; all ten carry the conserved stretch.
    trimmed = "T" * 30 + concrete("U515F") + "A" * 40
    reads = [FWD_SITE + CORE] + [trimmed] * 9
    path = write_fastq(tmp_path / "mixed.fastq", reads)

    primer_report = primer_qc.check_fastq(path)
    signature = identity.signature_report(path, min_motifs=1)
    call = identity.identity_call(primer_report=primer_report, signature=signature, method="auto")

    assert primer_report.anchored_rate < 0.5
    assert call.method == "signature"
    assert call.call == "16S"
    assert any("auto chose the signature" in line for line in call.evidence)


def test_random_reads_are_not_called_16s(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "noise.fastq", [RANDOM] * 5)
    signature = identity.signature_report(path, min_motifs=1)

    assert signature.rate == 0.0
    assert signature.call == "not_16S"


def test_alignment_method_states_its_cost() -> None:
    with pytest.raises(NotImplementedError, match="reference"):
        identity.identity_call(method="alignment")


def test_unknown_method_is_rejected() -> None:
    with pytest.raises(ValueError, match="unknown method"):
        identity.identity_call(method="magic")
