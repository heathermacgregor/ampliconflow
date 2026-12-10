"""Tests for the primer checker (qc.primers)."""

from __future__ import annotations

import gzip
from pathlib import Path

from ampliconflow.qc import primers as primer_qc
from ampliconflow.qc.primer_data import Primer

# 27F matches the snapshot sequence AGAGTTTGATCMTGGCTCAG with zero mismatches (M allows C).
FWD_SITE = "AGAGTTTGATCCTGGCTCAG"
# Concrete bases allowed by the 806R pattern GGACTACHVGGGTATCTAAT; this is its reverse complement.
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


def test_detects_forward_and_reverse_sites() -> None:
    hits = primer_qc.scan_sequence(AMPLICON)
    names = {hit.name: hit for hit in hits}

    assert "27F" in names
    assert "806R" in names
    assert names["27F"].orientation == "forward"
    assert names["27F"].offset == 0
    assert names["27F"].mismatches == 0
    assert names["806R"].orientation == "reverse"


def test_iupac_codes_match_any_allowed_base() -> None:
    # 806R carries H and V; the read uses A at both positions.
    assert "806R" in primer_qc.detect_primers(AMPLICON)

    flexible = Primer(name="Flex", seq="ACGTNNNNACGT", direction="Forward primer")
    read = "ACGTTCGAACGTTTTT"
    assert primer_qc.detect_primers(read, primer_set=(flexible,)) == ["Flex"]


def test_mismatch_budget_is_enforced() -> None:
    # Two substitutions inside the 27F site: tolerated at 2, rejected at 1.
    mutated = FWD_SITE[:5] + "AA" + FWD_SITE[7:]
    assert mutated != FWD_SITE

    tolerant = primer_qc.detect_primers(mutated + CORE, max_mismatches=2)
    strict = primer_qc.detect_primers(mutated + CORE, max_mismatches=1)
    assert "27F" in tolerant
    assert "27F" not in strict


def test_window_limits_where_a_primer_is_found() -> None:
    padded = RANDOM[:150] + FWD_SITE + "A" * 30
    hits = primer_qc.scan_sequence(padded, window=100)
    positions = {(hit.name, hit.end) for hit in hits}
    assert ("27F", "5prime") not in positions
    assert ("27F", "3prime") in positions


def test_check_fastq_reports_rates_and_respects_cap(tmp_path: Path) -> None:
    reads = [AMPLICON, AMPLICON, AMPLICON, RANDOM, RANDOM, RANDOM]
    path = write_fastq(tmp_path / "reads.fastq", reads)

    report = primer_qc.check_fastq(path, max_reads=10)
    assert report.reads_examined == 6
    found = {stat.name for stat in report.detected(0.4)}
    assert {"27F", "806R"} <= found
    assert report.detected(0.9) == ()

    capped = primer_qc.check_fastq(path, max_reads=4)
    assert capped.reads_examined == 4


def test_check_fastq_reads_gzip(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "reads.fastq.gz", [AMPLICON], gzipped=True)
    report = primer_qc.check_fastq(path)
    assert report.reads_examined == 1
    assert "27F" in report.primer_names


def test_contamination_frequencies(tmp_path: Path) -> None:
    adapter = primer_qc.ADAPTERS["TruSeq_Universal"]
    reads = [AMPLICON + adapter, AMPLICON, primer_qc.PHIX_SEQUENCE, RANDOM]
    path = write_fastq(tmp_path / "reads.fastq", reads)

    report = primer_qc.check_fastq(path)
    assert report.contamination["TruSeq_Universal"] == 0.25
    assert report.contamination["PhiX"] == 0.25


def test_clean_reads_report_no_primers(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "clean.fastq", [RANDOM, RANDOM])
    report = primer_qc.check_fastq(path)
    assert report.stats == ()


def test_reverse_complement_is_iupac_aware() -> None:
    assert primer_qc.reverse_complement("ACGTN") == "NACGT"
    assert primer_qc.reverse_complement("RYSWKM") == "KMWSRY"


def test_anchor_tolerance_gates_detection(tmp_path: Path) -> None:
    buried = RANDOM[:40] + FWD_SITE + CORE
    report = primer_qc.check_fastq(write_fastq(tmp_path / "buried.fastq", [buried]))
    stat = next(item for item in report.stats if item.name == "27F")

    assert stat.rate == 0.0
    assert stat.internal_rate == 1.0
    assert report.primer_state == "trimmed"


def test_primer_state_present_for_untrimmed_reads(tmp_path: Path) -> None:
    reads = [FWD_SITE + CORE for _ in range(5)]
    report = primer_qc.check_fastq(write_fastq(tmp_path / "whole.fastq", reads))

    assert report.primer_state == "present"


def test_error_rate_sets_the_per_primer_budget(tmp_path: Path) -> None:
    mutated = FWD_SITE[:5] + "AA" + FWD_SITE[7:]  # two substitutions in a 20-mer
    path = write_fastq(tmp_path / "mutated.fastq", [mutated + CORE])

    tolerant = primer_qc.check_fastq(path, error_rate=0.10, max_mismatches=2)
    strict = primer_qc.check_fastq(path, error_rate=0.05, max_mismatches=2)

    assert any(item.name == "27F" and item.rate == 1.0 for item in tolerant.stats)
    assert not any(item.name == "27F" and item.rate == 1.0 for item in strict.stats)


def test_alias_collapse_reports_one_entry_with_variants(tmp_path: Path) -> None:
    sequence = "ACGTACGTACGTACGTACGT"
    first = Primer(name="AlphaF", seq=sequence, direction="Forward primer")
    second = Primer(name="BetaF", seq=sequence, direction="Forward primer")
    read = sequence + "TTTT" + sequence

    report = primer_qc.check_fastq(
        write_fastq(tmp_path / "alias.fastq", [read]), primer_set=(first, second)
    )

    assert len(report.stats) == 1
    assert report.stats[0].variants == ("AlphaF", "BetaF")


def test_anchored_exact_and_internal_rates_are_separate(tmp_path: Path) -> None:
    reads = [FWD_SITE + CORE, RANDOM[:40] + FWD_SITE + CORE]
    report = primer_qc.check_fastq(write_fastq(tmp_path / "rates.fastq", reads))
    stat = next(item for item in report.stats if item.name == "27F")

    assert stat.rate == 0.5
    assert stat.exact_rate == 0.5
    assert stat.internal_rate == 0.5
    assert report.anchored_rate == 0.5
    assert report.primer_state == "present"


def test_primer_ends_reports_one_ended_libraries(tmp_path: Path) -> None:
    # Only the 3' site is present, which is the PRJEB21351 shape: a 17-mer at the
    # 5' end would not be called, and the old report still said "present".
    reads = [CORE + REV_SITE for _ in range(40)]
    path = write_fastq(tmp_path / "three_prime.fastq", reads)
    report = primer_qc.check_fastq(path, max_reads=100)
    assert report.primer_state == "present"
    assert report.primer_ends == "one"


def test_primer_ends_reports_both_ends_when_both_are_present(tmp_path: Path) -> None:
    reads = [AMPLICON for _ in range(40)]
    path = write_fastq(tmp_path / "both.fastq", reads)
    report = primer_qc.check_fastq(path, max_reads=100)
    assert report.primer_ends == "both"


def test_sites_collapses_a_reverse_complement_alias() -> None:
    stats = (
        primer_qc.PrimerStat("909F", "forward", 70, 0.7, 0.34, 0.0, 0.0, ends=("5prime",)),
        primer_qc.PrimerStat("907R", "reverse", 70, 0.7, 0.13, 0.0, 0.0, ends=("5prime",)),
        primer_qc.PrimerStat("27F", "forward", 40, 0.4, 0.3, 0.0, 0.0, ends=("5prime",)),
    )
    report = primer_qc.PrimerReport(
        path="x", reads_examined=100, window=100, max_mismatches=2, anchor_tolerance=5, stats=stats
    )
    sites = report.sites()
    assert len(sites) == 2
    assert any(set(group) == {"909F", "907R"} for group in sites)
