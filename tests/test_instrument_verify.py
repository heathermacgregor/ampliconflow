"""Tests for instrument verification (IN-1): metadata vs headers vs chemistry."""

from __future__ import annotations

from ampliconflow.qc.instrument import InstrumentReport, verify_instrument


def _header(platform: str | None, model_hint: str | None, instrument_id: str | None = None):
    return InstrumentReport(
        path="x.fastq.gz",
        reads_examined=100,
        styles={platform or "unknown": 100},
        platform=platform,
        instrument_id=instrument_id,
        run_id=None,
        model_hint=model_hint,
        confidence="high" if platform else "none",
        evidence=(),
    )


def test_metadata_platform_agrees_with_headers() -> None:
    verdict = verify_instrument(
        header=_header("illumina", "MiSeq", "M01234"),
        platform_metadata="ILLUMINA",
        model_metadata="Illumina MiSeq",
    )
    assert verdict["status"] == "pass"


def test_platform_mismatch_fails() -> None:
    verdict = verify_instrument(
        header=_header("illumina", "MiSeq"),
        platform_metadata="pacbio",
    )
    assert verdict["status"] == "fail"
    assert any(
        c["check"] == "platform_vs_headers" and c["status"] == "fail" for c in verdict["checks"]
    )


def test_model_mismatch_warns_but_does_not_fail() -> None:
    verdict = verify_instrument(
        header=_header("illumina", "NextSeq 500/550"),
        platform_metadata="illumina",
        model_metadata="Illumina MiSeq",
    )
    assert verdict["status"] == "warn"
    assert any(
        c["check"] == "model_vs_header_hint" and c["status"] == "warn" for c in verdict["checks"]
    )


def test_chemistry_contradicts_the_model() -> None:
    verdict = verify_instrument(
        header=_header("illumina", None),
        platform_metadata="illumina",
        model_metadata="Illumina MiSeq",
        chemistry="two-channel SBS (NextSeq/NovaSeq/MiniSeq class)",
    )
    assert any(
        c["check"] == "chemistry_vs_model" and c["status"] == "warn"
        for c in verdict["checks"]
    )


def test_rewritten_header_is_skipped_not_failed() -> None:
    verdict = verify_instrument(
        header=_header(None, None),
        platform_metadata="illumina",
        model_metadata="Illumina MiSeq",
        chemistry="short-read SBS, fixed-length kit",
    )
    assert verdict["status"] == "pass"
    assert any(
        c["check"] == "platform_vs_headers" and c["status"] == "skipped" for c in verdict["checks"]
    )
