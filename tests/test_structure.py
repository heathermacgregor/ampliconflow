"""Tests for read layout classification (qc.structure)."""

from __future__ import annotations

from pathlib import Path

from ampliconflow.qc import primers as primer_qc
from ampliconflow.qc import structure
from ampliconflow.qc.primer_data import get as get_primer
from ampliconflow.qc.primers import IUPAC_ALLOWED

FWD_SITE = "AGAGTTTGATCCTGGCTCAG"
CORE = "GACGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAACGAGAAAGCCCTTCGGGGTGAGTAAAGTGC"
ADAPTER = primer_qc.ADAPTERS["Nextera_Transposase"]


def concrete(primer_name: str) -> str:
    primer = get_primer(primer_name)
    assert primer is not None
    return "".join(IUPAC_ALLOWED[base][0] for base in primer.seq.upper())


REVERSE_SITE = primer_qc.reverse_complement(concrete("806R"))
RANDOM = "TTGGCACCTAGCTACGATCGGATTCAGGCATCGATCGGATACGCATGCATCGTAGCTAGCTAGCATCG"


def write_fastq(path: Path, sequences: list[str]) -> Path:
    payload = "".join(
        f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n"
        for index, sequence in enumerate(sequences, start=1)
    )
    path.write_text(payload)
    return path


def test_bare_primer_layout() -> None:
    layout = structure.classify_read(FWD_SITE + CORE)

    assert layout.archetype == structure.BARE_PRIMER
    assert layout.leader_length == 0
    assert layout.primer is not None


def test_barcode_plus_spacer_layout() -> None:
    layout = structure.classify_read("ACGTACGTACGT" + "NN" + FWD_SITE + CORE)

    assert layout.archetype == structure.OFFSET_PRIMER
    assert layout.leader == "ACGTACGTACGTNN"
    assert layout.leader_length == 14
    assert layout.barcoded is True


def test_spacer_only_layout() -> None:
    layout = structure.classify_read("NNN" + FWD_SITE + CORE)

    assert layout.archetype == structure.SPACER_PRIMER
    assert layout.leader_length == 3


def test_already_trimmed_read() -> None:
    layout = structure.classify_read(RANDOM)

    assert layout.archetype == structure.TRIMMED
    assert layout.primer is None


def test_conserved_region_library_is_not_called_barcoded(tmp_path: Path) -> None:
    # Same leader length every time, but the same sequence too: internal conserved sites.
    report = structure.structure_report(write_fastq(tmp_path / "internal.fastq", [CORE] * 5))

    assert report.interpretation is not None
    assert "not barcode-like" in report.interpretation


def test_barcoded_library_is_recognised(tmp_path: Path) -> None:
    reads = [
        "ACGTACGTACGT" + "NN" + FWD_SITE + CORE,
        "ACGTACGTACGT" + "NN" + FWD_SITE + CORE,
        "TTTTTTTTTTTT" + "NN" + FWD_SITE + CORE,
    ]
    report = structure.structure_report(write_fastq(tmp_path / "barcoded.fastq", reads))

    assert report.interpretation is not None
    assert "barcoded library" in report.interpretation
    assert report.modal_leader_share == 1.0


def test_adapter_read_through_is_recorded() -> None:
    layout = structure.classify_read(FWD_SITE + CORE + ADAPTER)

    assert layout.adapter == "Nextera_Transposase"


def test_internal_primer_site_is_flagged() -> None:
    layout = structure.classify_read(CORE[:40] + FWD_SITE + CORE)

    assert layout.internal_primer is not None


def test_short_insert_between_both_primers_is_flagged() -> None:
    layout = structure.classify_read(FWD_SITE + "ACGTACGTAC" + REVERSE_SITE)

    assert layout.reverse_primer is not None
    assert layout.short_insert is True


def test_report_composition_and_barcode_diversity(tmp_path: Path) -> None:
    reads = [
        "ACGTACGTACGT" + "NN" + FWD_SITE + CORE,
        "ACGTACGTACGT" + "NN" + FWD_SITE + CORE,
        "TTTTTTTTTTTT" + "NN" + FWD_SITE + CORE,
        FWD_SITE + CORE,
        RANDOM,
    ]
    report = structure.structure_report(write_fastq(tmp_path / "mixed.fastq", reads))

    assert report.reads_examined == 5
    assert report.archetypes[structure.OFFSET_PRIMER] == 3
    assert report.archetypes[structure.BARE_PRIMER] == 1
    assert report.archetypes[structure.TRIMMED] == 1
    assert report.dominant == structure.OFFSET_PRIMER
    assert report.leader_lengths[0][0] == 14
    assert 0 < report.barcode_diversity <= 1
    assert any("composition" in line for line in report.evidence)
