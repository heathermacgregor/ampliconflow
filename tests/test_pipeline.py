"""Tests for the local end-to-end orchestration (pipeline)."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

from click.testing import CliRunner

from ampliconflow import pipeline
from ampliconflow.cli import main

FIXTURES = Path(__file__).parent / "fixtures"
MOCK = FIXTURES / "mock_DRR409460_r1_200.fastq.gz"
CALEDNA = FIXTURES / "caledna_adapters_SRR13730750_r1_200.fastq.gz"
PAIR_R1 = FIXTURES / "pair_16s_DRR751721_r1_200.fastq.gz"
PAIR_R2 = FIXTURES / "pair_16s_DRR751721_r2_200.fastq.gz"


def build_input(tmp_path: Path, fixture: Path = MOCK, name: str = "SRR111.fastq.gz") -> Path:
    root = tmp_path / "PRJNA999999"
    root.mkdir()
    shutil.copy(fixture, root / name)
    return root


def build_paired_input(tmp_path: Path, accession: str = "SRR222") -> Path:
    root = tmp_path / "PRJNA999999"
    root.mkdir()
    shutil.copy(PAIR_R1, root / f"{accession}_1.fastq.gz")
    shutil.copy(PAIR_R2, root / f"{accession}_2.fastq.gz")
    return root


def test_end_to_end_writes_reports_and_manifest(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    result = pipeline.run_pipeline(source, tmp_path / "out", max_reads=200)

    assert result.manifest.stages == ["discover", "qc", "trim"]
    assert result.manifest.study_accession == "PRJNA999999"
    assert result.passed is True
    assert result.manifest.exit_status == 0

    outcome = result.outcomes[0]
    assert outcome.run_accession == "SRR111"
    assert outcome.identity_call == "16S"
    assert outcome.gate_passed is True
    assert outcome.failed_checks == ()
    assert outcome.trim_validation_passed is True  # nothing to trim, so nothing to fail
    # The recorded verdict must agree with the gate, since both come from the same call.
    assert result.manifest.verdicts["SRR111"].passed is True
    assert result.manifest.verdicts["SRR111"].target_gene is not None

    report = json.loads(Path(outcome.report_path).read_text())
    for key in (
        "reads",
        "primers",
        "identity",
        "instrument",
        "fingerprint",
        "structure",
        "orientation",
        "gate",
        "verdict",
        "trim",
    ):
        assert key in report
    assert report["gate"]["thresholds"]["min_16s_rate"] == 0.5
    assert (tmp_path / "out" / "manifest.json").exists()


def test_second_run_reuses_artifacts_unless_forced(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    out = tmp_path / "out"
    first = pipeline.run_pipeline(source, out, max_reads=200)
    report_path = Path(first.outcomes[0].report_path)
    before = report_path.read_bytes()

    pipeline.run_pipeline(source, out, max_reads=200)  # skipped stages, nothing rewritten
    assert report_path.read_bytes() == before

    pipeline.run_pipeline(source, out, max_reads=200, force=True)
    assert report_path.read_bytes() != before  # recomputed, so the timestamp moved


def test_paired_run_merges_mates_into_a_stage(tmp_path: Path) -> None:
    source = build_paired_input(tmp_path)
    result = pipeline.run_pipeline(source, tmp_path / "out", max_reads=100)

    assert result.manifest.stages == ["discover", "qc", "trim", "merge"]
    outcome = result.outcomes[0]
    assert outcome.merged_path is not None
    assert outcome.merge_rate is not None and outcome.merge_rate > 0.5
    assert Path(outcome.merged_path).exists()

    report = json.loads(Path(outcome.report_path).read_text())
    assert report["merge"]["stats"]["merged"] > 0
    assert report["merge"]["stats"]["pairs"] == 100


def test_no_merge_leaves_a_paired_run_unmerged(tmp_path: Path) -> None:
    source = build_paired_input(tmp_path)
    result = pipeline.run_pipeline(source, tmp_path / "out", max_reads=100, do_merge=False)

    assert "merge" not in result.manifest.stages
    assert result.outcomes[0].merged_path is None
    assert not (tmp_path / "out" / "merged").exists()


def test_gate_failure_is_recorded_not_hidden(tmp_path: Path) -> None:
    source = build_input(tmp_path, CALEDNA)
    result = pipeline.run_pipeline(source, tmp_path / "out", max_reads=200)

    assert result.passed is False
    assert result.manifest.exit_status == 1
    assert "16S identity" in result.outcomes[0].failed_checks
    assert result.outcomes[0].identity_call == "not_16S"


def test_verdict_and_gate_agree_on_a_failing_run(tmp_path: Path) -> None:
    source = build_input(tmp_path, CALEDNA)
    result = pipeline.run_pipeline(source, tmp_path / "out", max_reads=200)

    assert result.manifest.verdicts["SRR111"].passed is False
    assert result.manifest.verdicts["SRR111"].target_gene is None
    assert result.manifest.exit_status == 1


def test_manifest_round_trip(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    out = tmp_path / "out"
    pipeline.run_pipeline(source, out, max_reads=100)

    manifest = pipeline.read_manifest(out)
    assert manifest.study_accession == "PRJNA999999"
    assert "SRR111" in manifest.verdicts
    assert manifest.counts["SRR111"] == 200
    assert manifest.tool_versions["ampliconflow"]


def test_cli_run_then_status(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    out = tmp_path / "out"
    runner = CliRunner()

    run_result = runner.invoke(main, ["run", str(source), "--out", str(out), "--max-reads", "100"])
    assert run_result.exit_code == 0, run_result.output
    assert "manifest ->" in run_result.output

    status_result = runner.invoke(main, ["status", str(out)])
    assert status_result.exit_code == 0, status_result.output
    assert "stages: discover, qc, trim" in status_result.output
    assert "SRR111" in status_result.output


def test_cli_exit_codes_follow_the_gate(tmp_path: Path) -> None:
    source = build_input(tmp_path, CALEDNA)
    runner = CliRunner()

    failing = runner.invoke(
        main, ["run", str(source), "--out", str(tmp_path / "a"), "--max-reads", "100"]
    )
    assert failing.exit_code == 1
    assert "gate failed" in failing.output

    ignored = runner.invoke(
        main,
        ["run", str(source), "--out", str(tmp_path / "b"), "--max-reads", "100", "--ignore-gate"],
    )
    assert ignored.exit_code == 0
    assert "gate failed" in ignored.output
