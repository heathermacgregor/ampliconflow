"""Tests for the 16S checker (qc.gene)."""

from __future__ import annotations

import gzip
from pathlib import Path

from ampliconflow.models import TargetGene
from ampliconflow.qc import gene

FWD_SITE = "AGAGTTTGATCCTGGCTCAG"
REV_SITE = "ATTAGATACCCTTGTAGTCC"
CORE = "GACGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAACGAGAAAGCCCTTCGGGGTGAGTAAAGTGC"
AMPLICON = FWD_SITE + CORE + REV_SITE
RANDOM = "TTGGCACCTAGCTACGATCGGATTCAGGCATCGATCGGATACGCATGCATCGTAGCTAGCTAGCATCG" * 3


def write_fastq(path: Path, reads: list[str], *, gzipped: bool = False) -> Path:
    payload = "".join(
        f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n"
        for index, sequence in enumerate(reads, start=1)
    )
    if gzipped:
        with gzip.open(path, "wt") as handle:
            handle.write(payload)
    else:
        path.write_text(payload)
    return path


def test_check_16s_passes_for_an_amplicon_read() -> None:
    verdict = gene.check_16s(AMPLICON, run_accession="ERR1")

    assert verdict.passed is True
    assert verdict.target_gene is TargetGene.RRNA_16S
    assert "27F" in verdict.primers
    # The read is 110 bp; a V1 to V4 span could not fit inside it, so no label.
    assert verdict.subfragment is None
    assert verdict.confidence == 1.0
    assert any("length=" in line for line in verdict.evidence)


def test_check_16s_labels_a_span_that_fits_the_read() -> None:
    long_read = FWD_SITE + CORE * 12 + REV_SITE  # 880 bp, spans V1 through V4
    verdict = gene.check_16s(long_read, run_accession="ERR9")

    assert verdict.passed is True
    assert verdict.subfragment == "V1-V4"
    assert any("primer pair spans V1-V4" in line for line in verdict.evidence)


def test_check_16s_rejects_a_short_sequence() -> None:
    verdict = gene.check_16s("ACGT" * 5, run_accession="ERR2")

    assert verdict.passed is False
    assert verdict.target_gene is None
    assert verdict.confidence == 0.0
    assert any("below 100" in line for line in verdict.evidence)


def test_check_16s_rejects_random_sequence() -> None:
    verdict = gene.check_16s(RANDOM, run_accession="ERR3")

    assert verdict.passed is False
    assert verdict.primers == []
    assert any("no known 16S primer" in line for line in verdict.evidence)


def test_check_16s_reads_report_and_verdict(tmp_path: Path) -> None:
    path = write_fastq(
        tmp_path / "run.fastq.gz", [AMPLICON, AMPLICON, AMPLICON, RANDOM], gzipped=True
    )
    report = gene.check_fastq(path, max_reads=10)

    assert report.reads_examined == 4
    assert report.reads_with_primer == 3
    assert report.rate == 0.75
    assert report.max_reads == 10
    assert report.passed is True

    verdict = gene.verdict(report, run_accession="SRR9")
    assert verdict.passed is True
    assert verdict.run_accession == "SRR9"
    assert verdict.subfragment is None
    assert any("cap 10" in line for line in verdict.evidence)


def test_verdict_defaults_to_file_stem(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "SRR12345.fastq", [AMPLICON])
    verdict = gene.verdict(gene.check_fastq(path))

    assert verdict.run_accession == "SRR12345"


def test_min_length_floor_blocks_short_reads_with_a_primer(tmp_path: Path) -> None:
    short = FWD_SITE + "ACGTACGTAC"  # 30 bp, carries 27F but is below the floor
    verdict = gene.check_16s(short)

    assert verdict.passed is False
    assert verdict.primers == []


def _concrete(primer_name: str) -> str:
    from ampliconflow.qc import primer_data
    from ampliconflow.qc.primers import IUPAC_ALLOWED

    primer = primer_data.get(primer_name)
    assert primer is not None
    return "".join(IUPAC_ALLOWED[base][0] for base in primer.seq.upper())


def test_length_check_confirms_a_v4_amplicon(tmp_path: Path) -> None:
    from ampliconflow.qc import primers as primer_qc

    forward = _concrete("U515F")
    reverse_site = primer_qc.reverse_complement(_concrete("806R"))
    padding = "A" * (301 - len(forward) - len(reverse_site) - len(CORE))
    read = forward + CORE + padding + reverse_site  # 301 bp, a typical merged V4 length

    report = gene.check_fastq(write_fastq(tmp_path / "v4.fastq", [read]))

    assert report.subfragment == "V4"
    assert report.expected_length == (250, 350)
    assert report.length_matches_region is True
    assert report.likely_merged is False


def test_length_check_flags_a_region_mismatch(tmp_path: Path) -> None:
    from ampliconflow.qc import primers as primer_qc

    forward = _concrete("U515F")
    reverse_site = primer_qc.reverse_complement(_concrete("806R"))
    read = forward + CORE * 5 + reverse_site  # about 390 bp, too long for V4

    report = gene.check_fastq(write_fastq(tmp_path / "long.fastq", [read]))

    assert report.subfragment == "V4"
    assert report.length_matches_region is False
    assert report.likely_merged is True

    evidence = gene.verdict(report).evidence
    assert any("merged reads likely: yes" in line for line in evidence)


def test_a_rare_primer_does_not_name_a_region(tmp_path: Path) -> None:
    """PRJNA1288356: 0.9% of reads carried U341F and that labelled two runs V3."""
    reads = [AMPLICON] + [RANDOM] * 99
    path = write_fastq(tmp_path / "rare.fastq", reads)

    report = gene.check_fastq(path, max_reads=200)

    assert report.rate == 0.01
    assert "U341F" not in report.region_primers and "341F" not in report.region_primers
    assert report.subfragment is None
    verdict = gene.verdict(report)
    assert any("region naming ignored" in line for line in verdict.evidence)
