"""Control-based tests: each control exercises the operation its ground truth covers.

A positive control only tests what its ground truth actually contains. The mock
community is 16S and good quality, but its primers are already gone, so it cannot test
primer detection or trimming. The LUCAS file still carries primers at the read ends, and
the CALeDNA file carries Nextera read-through plus poor quality. See docs/qc-controls.md.
"""

from __future__ import annotations

from pathlib import Path

from ampliconflow.qc import gate, identity, instrument, reads
from ampliconflow.qc import primers as primer_qc

FIXTURES = Path(__file__).parent / "fixtures"
MOCK = FIXTURES / "mock_DRR409460_r1_200.fastq.gz"
LUCAS = FIXTURES / "lucas_primers_SRR24061660_r1_200.fastq.gz"
CALEDNA = FIXTURES / "caledna_adapters_SRR13730750_r1_200.fastq.gz"


def _call_for(path: Path) -> identity.IdentityCall:
    primer_report = primer_qc.check_fastq(path, max_reads=200)
    signature = identity.signature_report(path, max_reads=200, min_motifs=1)
    return identity.identity_call(primer_report=primer_report, signature=signature, method="auto")


def test_mock_community_is_16s_and_passes_the_default_gate() -> None:
    """Positive control for identity and library quality (primers already trimmed)."""
    primer_report = primer_qc.check_fastq(MOCK, max_reads=200)
    signature = identity.signature_report(MOCK, max_reads=200, min_motifs=1)
    stats = reads.read_stats(MOCK, max_reads=200)
    call = identity.identity_call(primer_report=primer_report, signature=signature, method="auto")

    assert primer_report.primer_state == "absent"
    assert signature.rate >= 0.85
    assert call.call == "16S"
    assert (
        gate.evaluate(identity=call, primer_report=primer_report, read_stats=stats).passed is True
    )


def test_lucas_is_the_primer_detection_control() -> None:
    """Positive control for primer detection and trimming: primers sit at read ends."""
    primer_report = primer_qc.check_fastq(LUCAS, max_reads=200)
    call = _call_for(LUCAS)

    assert primer_report.primer_state == "present"
    assert primer_report.anchored_rate >= 0.3
    assert call.call == "16S"
    # At least one primer still matches exactly, not only fuzzily.
    assert max(stat.exact_rate for stat in primer_report.stats) >= 0.3


def test_caledna_is_the_adapter_and_low_quality_control() -> None:
    """Control for adapter detection and for a run that should fail identity."""
    primer_report = primer_qc.check_fastq(CALEDNA, max_reads=200)
    signature = identity.signature_report(CALEDNA, max_reads=200, min_motifs=1)
    stats = reads.read_stats(CALEDNA, max_reads=200)
    call = identity.identity_call(primer_report=primer_report, signature=signature, method="auto")
    result = gate.evaluate(identity=call, primer_report=primer_report, read_stats=stats)

    assert primer_report.contamination["Nextera_Transposase"] >= 0.3
    assert call.call == "not_16S"
    assert result.passed is False
    assert "16S identity" in {check.name for check in result.failed}
    assert stats.q30_rate is not None and stats.q30_rate < 0.70


def test_rewritten_headers_leave_the_instrument_unknown() -> None:
    """Documents the limit: archived files lose the instrument ID in their headers."""
    for path in (MOCK, LUCAS, CALEDNA):
        report = instrument.infer_instrument(path, max_reads=50)
        assert report.platform is None
        assert report.confidence == "none"
        assert "sra_rewritten" in report.styles
