"""Control-based tests: each control exercises the operation its ground truth covers.

A positive control only tests what its ground truth actually contains. The mock
community is 16S and good quality, but its primers are already gone, so it cannot test
primer detection or trimming. The LUCAS file still carries primers at the read ends, and
the CALeDNA file carries Nextera read-through plus poor quality. See docs/qc-controls.md.
"""

from __future__ import annotations

from pathlib import Path

from ampliconflow.qc import gate, identity, instrument, merge, orientation, reads
from ampliconflow.qc import primers as primer_qc

FIXTURES = Path(__file__).parent / "fixtures"
MOCK = FIXTURES / "mock_DRR409460_r1_200.fastq.gz"
LUCAS = FIXTURES / "lucas_primers_SRR24061660_r1_200.fastq.gz"
CALEDNA = FIXTURES / "caledna_adapters_SRR13730750_r1_200.fastq.gz"
# Synthetic controls (tools/make_controls.py): constructed ground truth, labelled synthetic.
PHIX_SPIKE = FIXTURES / "mock_DRR409460_r1_200_phix2.fastq.gz"
LOWQ = FIXTURES / "mock_DRR409460_r1_200_lowq.fastq.gz"
# True negative control: a real 18S amplicon library, which must not read as 16S.
NON16S = FIXTURES / "non16s_18s_DRR014055_200.fastq.gz"
# Real primer-bearing mate pair (V3-V4), for orientation and mate classification.
PAIR_R1 = FIXTURES / "pair_16s_DRR751721_r1_200.fastq.gz"
PAIR_R2 = FIXTURES / "pair_16s_DRR751721_r2_200.fastq.gz"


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


def test_phix_spike_is_detected_and_fails_the_gate() -> None:
    """Synthetic positive control for PhiX contamination: 2% of the mock reads are
    replaced with PhiX174 reads that carry the detector's marker. Ground truth is
    constructed (see tools/make_controls.py), so this control is labelled synthetic."""
    primer_report = primer_qc.check_fastq(PHIX_SPIKE, max_reads=200)
    call = _call_for(PHIX_SPIKE)
    stats = reads.read_stats(PHIX_SPIKE, max_reads=200)
    result = gate.evaluate(identity=call, primer_report=primer_report, read_stats=stats)

    assert primer_report.contamination["PhiX"] >= 0.02
    assert call.call == "16S"  # the spike does not change the library's identity
    assert result.passed is False
    assert "PhiX" in {check.name for check in result.failed}


def test_degraded_quality_control_warns_but_keeps_identity() -> None:
    """Synthetic control for degraded base quality: the mock quality strings are
    rewritten to a low, 3'-tapering ramp (tools/make_controls.py). The identity is
    unchanged, so the gate warns on base quality only and still passes."""
    primer_report = primer_qc.check_fastq(LOWQ, max_reads=200)
    call = _call_for(LOWQ)
    stats = reads.read_stats(LOWQ, max_reads=200)
    result = gate.evaluate(identity=call, primer_report=primer_report, read_stats=stats)

    assert stats.q30_rate is not None and stats.q30_rate < 0.70
    assert call.call == "16S"
    assert result.passed is True
    assert "base quality" in {check.name for check in result.warned}


def test_18s_library_is_a_true_negative_control() -> None:
    """Negative control for identity: a real 18S amplicon run scores below the 16S
    signature and fails the gate. It is the counterpart to the mock, and it replaces the
    `test_non16s` file, which scored 75.8% and so was never a valid negative."""
    primer_report = primer_qc.check_fastq(NON16S, max_reads=200)
    call = _call_for(NON16S)
    stats = reads.read_stats(NON16S, max_reads=200)
    result = gate.evaluate(identity=call, primer_report=primer_report, read_stats=stats)

    assert call.call == "not_16S"
    assert result.passed is False
    assert "16S identity" in {check.name for check in result.failed}


def test_real_mate_pair_classifies_as_forward_and_reverse() -> None:
    """Orientation control: a real primer-bearing pair must read as one mate of a
    pair, not as concatenated. The run is V3-V4 with primers present, and the reads
    carry conserved-region primer look-alikes in the middle, which used to be read as
    junctions (docs/qc-controls.md)."""
    forward = orientation.orientation_report(PAIR_R1, max_reads=200)
    reverse = orientation.orientation_report(PAIR_R2, max_reads=200)

    # Neither mate is concatenated; the conserved-region look-alikes in the middle of
    # every read must not be read as mate junctions.
    assert forward.concatenated_rate < 0.10
    assert reverse.concatenated_rate < 0.10
    assert "do not merge" not in forward.merge_advice
    assert forward.dominant == orientation.FORWARD
    assert "merge as paired-end" in forward.merge_advice


def test_real_pair_merges_to_the_amplicon_length(tmp_path: Path) -> None:
    """Control for paired-end merging: a real V3-V4 pair merges to the amplicon, and the
    merged reads pass the same identity check as the pair (16S, primers present). The
    expected amplicon for V3-V4 is 400 to 500 bp."""
    merged_path = tmp_path / "DRR751721.merged.fastq.gz"
    stats = merge.merge_file(PAIR_R1, PAIR_R2, merged_path, write_max_reads=200)

    assert stats.pairs == 200
    assert stats.merged_rate >= 0.75
    assert 440 <= stats.length_median <= 480
    assert stats.mean_overlap > 50

    primer_report = primer_qc.check_fastq(merged_path, max_reads=200)
    call = _call_for(merged_path)
    report = orientation.orientation_report(merged_path, max_reads=200)

    assert call.call == "16S"
    assert primer_report.primer_state == "present"
    # A merged read holds both primers, so the checker advises against merging again.
    assert "do not merge again" in report.merge_advice


def test_rewritten_headers_leave_the_instrument_unknown() -> None:
    """Documents the limit: archived files lose the instrument ID in their headers."""
    for path in (MOCK, LUCAS, CALEDNA):
        report = instrument.infer_instrument(path, max_reads=50)
        assert report.platform is None
        assert report.confidence == "none"
        assert "sra_rewritten" in report.styles
