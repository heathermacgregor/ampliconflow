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


def test_alignment_report_counts_hits(tmp_path: Path) -> None:
    reads = write_fastq(tmp_path / "reads.fastq", [CORE])
    udb = tmp_path / "ref.udb"
    udb.write_text("placeholder")

    def runner(argv: list[str]) -> tuple[int, str, str]:
        out = Path(argv[argv.index("--uc") + 1])
        out.write_text("H\t1\t*\t*\t*\t*\t*\t*\tref\nN\t2\t*\t*\t*\t*\t*\t*\t*\n")
        return 0, "", ""

    report = identity.alignment_report(reads, udb=udb, runner=runner)

    assert report.reads_examined == 2
    assert report.hits == 1
    assert report.rate == pytest.approx(0.5)
    assert report.reference == str(udb)


def test_auto_prefers_the_alignment_over_the_signature(tmp_path: Path) -> None:
    # A trimmed library: no anchored primers, but the reads align to the reference.
    read = "T" * 30 + concrete("U515F") + "A" * 40
    path = write_fastq(tmp_path / "trimmed.fastq", [read] * 5)

    primer_report = primer_qc.check_fastq(path)
    signature = identity.signature_report(path, min_motifs=1)
    alignment = identity.AlignmentReport(
        reference="silva.udb", reads_examined=100, hits=95, rate=0.95, min_identity=0.8
    )
    call = identity.identity_call(
        primer_report=primer_report,
        signature=signature,
        alignment=alignment,
        method="auto",
    )

    assert call.method == "alignment"
    assert call.call == "16S"
    assert any("alignment against silva.udb" in line for line in call.evidence)


def test_alignment_flags_a_low_hit_rate_as_not_16s(tmp_path: Path) -> None:
    alignment = identity.AlignmentReport(
        reference="silva.udb", reads_examined=100, hits=3, rate=0.03, min_identity=0.8
    )
    call = identity.identity_call(alignment=alignment, method="alignment")
    assert call.call == "not_16S"


def test_alignment_method_needs_a_report() -> None:
    with pytest.raises(ValueError, match="alignment report"):
        identity.identity_call(method="alignment")


def test_unknown_method_is_rejected() -> None:
    with pytest.raises(ValueError, match="unknown method"):
        identity.identity_call(method="magic")


def test_alignment_is_capped_to_a_sample(tmp_path: Path) -> None:
    # vsearch has no read cap, so an uncapped call aligns the whole FASTQ against the whole
    # reference (measured: >20 min on one real run). The sample is what a rate needs.
    reads = write_fastq(tmp_path / "big.fastq", [CORE] * 40)
    udb = tmp_path / "ref.udb"
    udb.write_text("placeholder")
    seen: dict[str, int] = {}

    def runner(argv: list[str]) -> tuple[int, str, str]:
        aligned = Path(argv[argv.index("--usearch_global") + 1])
        seen["records"] = sum(
            1 for line in aligned.read_text().splitlines() if line.startswith("@")
        )
        Path(argv[argv.index("--uc") + 1]).write_text("N\t1\t*\t*\t*\t*\t*\t*\t*\n")
        return 0, "", ""

    report = identity.alignment_report(reads, udb=udb, max_reads=10, runner=runner)

    assert seen["records"] == 10
    assert report.reads_examined == 1  # the fake runner returned one record


def test_alignment_keeps_the_uc_when_asked(tmp_path: Path) -> None:
    # the region call reads the anchored placements off the same run, so the UC must survive
    reads = write_fastq(tmp_path / "reads.fastq", [CORE])
    udb = tmp_path / "ref.udb"
    udb.write_text("placeholder")
    kept = tmp_path / "kept.uc"

    def runner(argv: list[str]) -> tuple[int, str, str]:
        Path(argv[argv.index("--uc") + 1]).write_text("H\t1\t*\t*\t*\t*\t*\t*\tref\n")
        return 0, "", ""

    identity.alignment_report(reads, udb=udb, runner=runner, keep_uc=kept)

    assert kept.read_text().startswith("H\t")


def test_the_identity_check_reads_both_strands(tmp_path: Path) -> None:
    """A reverse-oriented library is still 16S; one strand called those runs not_16S."""
    reads = write_fastq(tmp_path / "r.fastq", [CORE])
    udb = tmp_path / "ref.udb"
    udb.write_text("placeholder")
    seen: list[list[str]] = []

    def runner(argv: list[str]) -> tuple[int, str, str]:
        seen.append(argv)
        Path(argv[argv.index("--uc") + 1]).write_text("H\t1\t*\t*\t*\t*\t*\t*\tref\n")
        return 0, "", ""

    identity.alignment_report(reads, udb=udb, runner=runner)

    assert seen and seen[0][seen[0].index("--strand") + 1] == "both"


def test_the_read_level_filter_keeps_only_reads_that_align(tmp_path):
    """A run-level check says "is this run 16S"; this one says "is this read 16S"."""
    reads = tmp_path / "reads.fastq.gz"
    import gzip

    with gzip.open(reads, "wt") as handle:
        for name in ("r1", "r2", "r3"):
            handle.write(f"@{name}\nACGTACGTAC\n+\nIIIIIIIIII\n")
    udb = tmp_path / "ref.udb"
    udb.write_text("placeholder")

    def runner(argv):
        uc = Path(argv[argv.index("--uc") + 1])
        # r1 aligns, r3 aligns worse than the cutoff, r2 does not align at all
        uc.write_text(
            "H\t1\t10\t99.0\t+\t0\t0\t10M\tr1\tref\nH\t2\t10\t70.0\t+\t0\t0\t10M\tr3\tref\n"
        )
        return 0, "", ""

    from ampliconflow.qc.identity import filter_reads_to_16s

    stats = filter_reads_to_16s(
        reads, udb=udb, out_path=tmp_path / "kept.fastq.gz", min_identity=0.8, runner=runner
    )

    assert stats["reads"] == 3 and stats["kept"] == 1
    assert abs(float(stats["share"]) - 1 / 3) < 1e-6
    with gzip.open(tmp_path / "kept.fastq.gz", "rt") as handle:
        kept = [line for line in handle if line.startswith("@")]
    assert kept == ["@r1\n"]  # r3 is in the UC but below the identity, so the run-level id drops it
    assert "usearch_global" in stats["method"]


def test_an_empty_filter_is_not_handed_to_the_engine(tmp_path):
    """An empty FASTQ fails inside the engine; the caller is left the unfiltered reads."""
    import gzip

    from ampliconflow.qc.identity import filter_reads_to_16s

    reads = tmp_path / "reads.fastq.gz"
    with gzip.open(reads, "wt") as handle:
        handle.write("@r1\nACGTACGTAC\n+\nIIIIIIIIII\n")
    udb = tmp_path / "ref.udb"
    udb.write_text("placeholder")

    def runner(argv):
        Path(argv[argv.index("--uc") + 1]).write_text("")
        return 0, "", ""

    stats = filter_reads_to_16s(reads, udb=udb, out_path=tmp_path / "kept.fastq.gz", runner=runner)

    assert stats["kept"] == 0 and stats["share"] == 0.0
    assert "note" in stats
    assert not (tmp_path / "kept.fastq.gz").exists()
    # the returned path points at the reads that were kept, never at the removed output
    assert stats["output"] == str(reads)


def test_the_read_filter_matches_labels_that_carry_an_illumina_suffix(tmp_path):
    """dnaio gives the whole header; vsearch labels a query with its first token.

    Measured on PRJEB102573: 722 hits in the UC file and 0 reads kept, because every header
    read "ERR16091200.1 D6OWM:00016:00593" while the UC said "ERR16091200.1".
    """
    import gzip

    from ampliconflow.qc.identity import filter_reads_to_16s

    reads = tmp_path / "reads.fastq.gz"
    with gzip.open(reads, "wt") as handle:
        handle.write("@ERR1.1 1:N:0:ATCACG\nACGTACGTAC\n+\nIIIIIIIIII\n")
        handle.write("@ERR1.2 1:N:0:ATCACG\nACGTACGTAC\n+\nIIIIIIIIII\n")
    udb = tmp_path / "ref.udb"
    udb.write_text("placeholder")

    def runner(argv):
        uc = Path(argv[argv.index("--uc") + 1])
        # a hit with an insertion operation: the placement parser would drop it, the filter
        # must not, and the label is the header's first token with no suffix
        uc.write_text("H\t1\t10\t97.5\t+\t0\t0\t4M1I5M\tERR1.1\tref\n")
        return 0, "", ""

    stats = filter_reads_to_16s(
        reads, udb=udb, out_path=tmp_path / "kept.fastq.gz", min_identity=0.8, runner=runner
    )

    assert stats["reads"] == 2 and stats["kept"] == 1
    with gzip.open(tmp_path / "kept.fastq.gz", "rt") as handle:
        text = handle.read()
    assert text.startswith("@ERR1.1 1:N:0:ATCACG")  # the header is preserved in full
    assert "ERR1.2" not in text


def test_the_alignment_writes_its_scratch_where_it_is_told(tmp_path):
    """The node's temp dir filled up under twenty-four tasks; the caller can redirect it."""
    import gzip

    from ampliconflow.qc import identity

    reads = tmp_path / "reads.fastq.gz"
    with gzip.open(reads, "wt") as handle:
        for i in range(5):
            handle.write(f"@r{i}\nACGTACGTAC\n+\nIIIIIIIIII\n")
    udb = tmp_path / "ref.udb"
    udb.write_text("placeholder")
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    seen: list[str] = []

    def runner(argv):
        uc = Path(argv[argv.index("--uc") + 1])
        seen.append(str(uc))
        Path(uc).write_text("H\t1\t10\t99.0\t+\t0\t0\t10M\tr1\tref\n")
        return 0, "", ""

    report = identity.alignment_report(reads, udb=udb, max_reads=5, runner=runner, tmp_dir=scratch)

    assert report.hits >= 1
    assert seen and str(scratch) in seen[0]


def test_a_primer_only_call_carries_a_warning(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "whole.fastq", [FWD_SITE + CORE] * 5)
    primer_report = primer_qc.check_fastq(path)
    signature = identity.signature_report(path)
    call = identity.identity_call(primer_report=primer_report, signature=signature, method="auto")

    assert call.method == "primer"
    assert call.warning is not None and "primer evidence only" in call.warning
    assert any("primer evidence only" in line for line in call.evidence)


def test_a_signature_call_has_no_primer_warning(tmp_path: Path) -> None:
    trimmed = "T" * 30 + concrete("U515F") + "A" * 40
    path = write_fastq(tmp_path / "trimmed.fastq", [trimmed] * 5)
    primer_report = primer_qc.check_fastq(path)
    signature = identity.signature_report(path, min_motifs=1)
    call = identity.identity_call(primer_report=primer_report, signature=signature, method="auto")

    assert call.method == "signature"
    assert call.warning is None
