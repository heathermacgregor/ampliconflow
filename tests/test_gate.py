"""Tests for the QC gate (qc.gate)."""

from __future__ import annotations

from pathlib import Path

from ampliconflow.qc import gate, identity, reads
from ampliconflow.qc import primers as primer_qc

FWD_SITE = "AGAGTTTGATCCTGGCTCAG"
CORE = "GACGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAACGAGAAAGCCCTTCGGGGTGAGTAAAGTGC"
AMPLICON = FWD_SITE + CORE
ADAPTER = primer_qc.ADAPTERS["TruSeq_Universal"]


def write_fastq(path: Path, sequences: list[str]) -> Path:
    payload = "".join(
        f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n"
        for index, sequence in enumerate(sequences, start=1)
    )
    path.write_text(payload)
    return path


def _checks(result: gate.GateResult) -> dict[str, gate.Check]:
    return {check.name: check for check in result.checks}


def test_gate_fails_on_phix(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "phix.fastq", [primer_qc.PHIX_SEQUENCE] * 5)
    primer_report = primer_qc.check_fastq(path)
    call = identity.identity_call(primer_report=primer_report, method="primer")
    result = gate.evaluate(
        identity=call,
        primer_report=primer_report,
        read_stats=reads.read_stats(path),
    )

    assert _checks(result)["PhiX"].status == gate.FAIL
    assert result.passed is False
    # The same reads carry no 16S primer, so the identity check fails as well.
    assert "PhiX" in {check.name for check in result.failed}
    assert "16S identity" in {check.name for check in result.failed}


def test_gate_warns_on_adapter_read_through(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "adapter.fastq", [AMPLICON + ADAPTER] * 5)
    primer_report = primer_qc.check_fastq(path)
    call = identity.identity_call(primer_report=primer_report, method="primer")
    result = gate.evaluate(
        identity=call,
        primer_report=primer_report,
        read_stats=reads.read_stats(path),
    )

    assert _checks(result)["adapter read-through"].status == gate.WARN
    assert result.passed is True


def test_gate_warns_on_unknown_identity() -> None:
    call = identity.IdentityCall(method="signature", call="unknown", rate=0.0, evidence=())
    result = gate.evaluate(identity=call)

    assert _checks(result)["16S identity"].status == gate.WARN
    assert result.passed is True


def test_gate_passes_a_clean_amplicon(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "clean.fastq", [AMPLICON] * 5)
    primer_report = primer_qc.check_fastq(path)
    signature = identity.signature_report(path)
    call = identity.identity_call(primer_report=primer_report, signature=signature, method="auto")
    result = gate.evaluate(
        identity=call,
        primer_report=primer_report,
        read_stats=reads.read_stats(path),
        thresholds=gate.Thresholds(min_reads=1),
    )

    assert result.passed is True
    assert result.failed == ()
    assert _checks(result)["16S identity"].status == gate.PASS


def test_low_read_count_and_quality_warn(tmp_path: Path) -> None:
    path = write_fastq(tmp_path / "few.fastq", [AMPLICON])
    stats = reads.read_stats(path)
    call = identity.IdentityCall(method="primer", call="16S", rate=1.0, evidence=())

    result = gate.evaluate(identity=call, read_stats=stats)

    assert _checks(result)["reads sampled"].status == gate.WARN
    assert _checks(result)["base quality"].status == gate.PASS
    assert result.passed is True


def test_gate_warns_when_the_length_contradicts_the_region() -> None:
    from types import SimpleNamespace

    report = SimpleNamespace(
        subfragment="V4",
        expected_length=(250, 350),
        length_matches_region=False,
        mean_length=900.0,
    )
    call = identity.IdentityCall(method="primer", call="16S", rate=1.0, evidence=())
    result = gate.evaluate(identity=call, gene_report=report)

    assert _checks(result)["amplicon length"].status == gate.WARN
    assert result.passed is True


def test_gate_passes_a_length_that_matches_the_region() -> None:
    from types import SimpleNamespace

    report = SimpleNamespace(
        subfragment="V4",
        expected_length=(250, 350),
        length_matches_region=True,
        mean_length=300.0,
    )
    call = identity.IdentityCall(method="primer", call="16S", rate=1.0, evidence=())
    result = gate.evaluate(identity=call, gene_report=report)

    assert _checks(result)["amplicon length"].status == gate.PASS


def test_gate_warns_on_a_poly_g_signature() -> None:
    from types import SimpleNamespace

    call = identity.IdentityCall(method="primer", call="16S", rate=1.0, evidence=())
    result = gate.evaluate(identity=call, fingerprint=SimpleNamespace(poly_g_rate=0.30))

    assert _checks(result)["poly-G signature"].status == gate.WARN
    assert result.passed is True  # a chemistry hint, not a failure


def test_gate_passes_a_low_poly_g_rate() -> None:
    from types import SimpleNamespace

    call = identity.IdentityCall(method="primer", call="16S", rate=1.0, evidence=())
    result = gate.evaluate(identity=call, fingerprint=SimpleNamespace(poly_g_rate=0.0))

    assert _checks(result)["poly-G signature"].status == gate.PASS


def test_the_gate_is_marker_relative() -> None:
    """The call is relative to the marker the run was expected to be.

    The marker's own name passes, its negation fails, and a call for a different marker is a
    failure of the expected one, not a name the gate happens not to know.
    """
    expected = identity.IdentityCall(method="signature", call="16S", rate=1.0, evidence=())
    assert _checks(gate.evaluate(identity=expected))["16S identity"].status == gate.PASS

    other = identity.IdentityCall(
        marker="ITS", method="signature", call="ITS", rate=1.0, evidence=()
    )
    assert _checks(gate.evaluate(identity=other))["ITS identity"].status == gate.PASS

    wrong = identity.IdentityCall(
        marker="16S", method="signature", call="ITS", rate=1.0, evidence=()
    )
    assert _checks(gate.evaluate(identity=wrong))["16S identity"].status == gate.FAIL
