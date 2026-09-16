"""Tests for the local end-to-end orchestration (pipeline)."""

from __future__ import annotations

import json
import shutil
import time
from pathlib import Path

import pytest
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
        "qc_schema_version",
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

    # The report timestamp has second resolution, so a forced rerun has to land in a
    # later second for its bytes to differ (the stage is fast now, so wait one out).
    time.sleep(1.1)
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
    # Every pair is merged, because the table is full depth by default; the 100-read cap
    # bounds the QC sampling, not the file the release table is built from.
    assert report["merge"]["stats"]["pairs"] == 200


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


def _fake_vsearch(calls: list[list[str]]):
    """A fake vsearch for the feature stages: writes canned output per flag."""

    outputs = {
        "--output": ">u1;size=3\nACGTACGT\n",
        "--centroids": ">f1;size=3\nACGTACGT\n",
        "--nonchimeras": ">f1;size=3\nACGTACGT\n",
        "--chimeras": ">c1;size=1\nACGTACGA\n",
        "--uc": "H\tread1\tf1\t*\t*\t99.0\t8\t0\t0\t.\n",
        "--tabbedout": "f1\td:Bacteria,p:Pseudomonadota\n",
    }

    def runner(argv: list[str]) -> tuple[int, str, str]:
        calls.append(argv)
        for flag, content in outputs.items():
            if flag in argv:
                dest = Path(argv[argv.index(flag) + 1])
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_text(content)
        return 0, "", ""

    return runner


def test_run_pipeline_with_engine_wires_the_feature_stages(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    out = tmp_path / "out"
    calls: list[list[str]] = []
    result = pipeline.run_pipeline(
        source,
        out,
        max_reads=200,
        engine="vsearch",
        taxonomy_ref=tmp_path / "ref.udb",
        engine_runner=_fake_vsearch(calls),
        engine_finder=lambda name: "/usr/bin/" + name,
    )

    assert result.manifest.stages == [
        "discover",
        "qc",
        "trim",
        "denoise",
        "cluster",
        "taxonomy",
        "table",
    ]
    feature = result.manifest.feature_table
    assert feature is not None
    assert (feature.engine, feature.mode) == ("vsearch", "asv")
    assert (feature.features, feature.samples) == (1, 1)
    assert feature.reference == str(tmp_path / "ref.udb")
    assert (out / "table" / "counts.parquet").exists()
    assert (out / "footprint.json").exists()
    # RF-1: the comparability reference is recorded (as None here, no --identity-ref) and
    # the sintax cutoff travels with the run.
    assert "comparability_reference" in result.manifest.processing
    assert result.manifest.processing["sintax_cutoff"] == 0.80
    assert result.manifest.processing["thresholds"]["poly_g_warn"] == 0.10
    assert result.manifest.processing["chimera_method"] == "uchime3_denovo"


def test_run_pipeline_without_engine_stays_engine_free(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    result = pipeline.run_pipeline(source, tmp_path / "out", max_reads=200)
    assert result.manifest.feature_table is None
    assert "denoise" not in result.manifest.stages


@pytest.mark.skipif(shutil.which("vsearch") is not None, reason="vsearch is installed here")
def test_cli_engine_without_the_binary_is_a_clean_error(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "run",
            str(source),
            "--out",
            str(tmp_path / "o"),
            "--max-reads",
            "100",
            "--engine",
            "vsearch",
        ],
    )
    assert result.exit_code != 0
    assert "vsearch" in result.output
    assert "Traceback" not in result.output


def test_run_warns_about_poor_options_but_still_runs(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    runner = CliRunner()
    result = runner.invoke(
        main,
        ["run", str(source), "--out", str(tmp_path / "o"), "--max-reads", "100", "--no-trim"],
    )
    assert result.exit_code == 0, result.output
    assert "TR001" in result.output  # trim disabled
    assert "QC001" in result.output  # too few reads sampled


def test_run_strict_refuses_on_warnings(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "run",
            str(source),
            "--out",
            str(tmp_path / "o"),
            "--max-reads",
            "100",
            "--no-trim",
            "--strict",
        ],
    )
    assert result.exit_code != 0
    assert "refusing under --strict" in result.output


def test_run_from_a_samplesheet(tmp_path: Path) -> None:
    reads = tmp_path / "reads"
    reads.mkdir()
    shutil.copy(MOCK, reads / "a.fastq.gz")
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("sample\tr1\tstudy\nSRR9\treads/a.fastq.gz\tPRJNA999999\n")
    runner = CliRunner()
    result = runner.invoke(
        main,
        ["run", "--samplesheet", str(sheet), "--out", str(tmp_path / "o"), "--max-reads", "200"],
    )
    assert result.exit_code == 0, result.output
    assert "SRR9" in result.output


def test_run_json_output(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "--json",
            "run",
            str(source),
            "--out",
            str(tmp_path / "o"),
            "--max-reads",
            "100",
            "--no-warnings",
        ],
    )
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    assert payload["study"] == "PRJNA999999"
    assert payload["runs"][0]["run_accession"] == "SRR111"
    assert payload["passed"] is True


def test_status_json_output(tmp_path: Path) -> None:
    source = build_input(tmp_path)
    out = tmp_path / "out"
    pipeline.run_pipeline(source, out, max_reads=100)
    result = CliRunner().invoke(main, ["--json", "status", str(out)])
    assert result.exit_code == 0, result.output
    assert json.loads(result.output)["study_accession"] == "PRJNA999999"


def test_parallel_runs_match_sequential(tmp_path: Path, socket_enabled) -> None:
    root = tmp_path / "PRJNA999999"
    root.mkdir()
    shutil.copy(MOCK, root / "SRR1.fastq.gz")
    shutil.copy(MOCK, root / "SRR2.fastq.gz")

    sequential = pipeline.run_pipeline(root, tmp_path / "seq", max_reads=100)
    parallel = pipeline.run_pipeline(root, tmp_path / "par", max_reads=100, jobs=2)

    assert [o.run_accession for o in parallel.outcomes] == [
        o.run_accession for o in sequential.outcomes
    ]
    assert [o.gate_passed for o in parallel.outcomes] == [
        o.gate_passed for o in sequential.outcomes
    ]
    assert set(parallel.manifest.verdicts) == set(sequential.manifest.verdicts)
    assert parallel.manifest.stages == sequential.manifest.stages


def test_feature_reads_choice(tmp_path: Path) -> None:
    merged = tmp_path / "a.merged.fastq.gz"
    trimmed = tmp_path / "a.trimmed.fastq.gz"
    original = tmp_path / "a.fastq.gz"
    for path in (merged, trimmed, original):
        path.write_bytes(b"")
    choose = pipeline._feature_reads_for
    assert choose("auto", merged, trimmed, original, 0.1) == trimmed  # low merge: keep reads
    assert choose("auto", merged, trimmed, original, 0.9) == merged
    assert choose("auto", merged, trimmed, original, None) == trimmed
    assert choose("merged", merged, trimmed, original, 0.1) == merged
    assert choose("trimmed", merged, trimmed, original, 0.9) == trimmed


def test_run_records_the_feature_read_source(tmp_path: Path) -> None:
    source = build_input(tmp_path)  # single-end, so no merge: the trimmed reads
    result = pipeline.run_pipeline(
        source,
        tmp_path / "out",
        max_reads=200,
        engine="vsearch",
        engine_runner=_fake_vsearch([]),
        engine_finder=lambda name: "/usr/bin/" + name,
    )
    assert result.manifest.feature_table.read_source == "trimmed"


def build_mixed_locus_input(tmp_path: Path) -> Path:
    """One 16S run and one ITS run (the CALeDNA fixture is called not_16S), same study."""
    root = tmp_path / "PRJNA999999"
    root.mkdir()
    shutil.copy(MOCK, root / "SRR901.fastq.gz")
    shutil.copy(CALEDNA, root / "SRR902.fastq.gz")
    return root


def test_a_not_16s_run_is_tossed_and_the_study_still_releases(tmp_path: Path) -> None:
    """An ITS library beside a 16S library: tossed, not denoised against 16S, not released."""
    source = build_mixed_locus_input(tmp_path)
    out = tmp_path / "out"
    calls: list[list[str]] = []
    result = pipeline.run_pipeline(
        source,
        out,
        max_reads=200,
        engine="vsearch",
        taxonomy_ref=tmp_path / "ref.udb",
        engine_runner=_fake_vsearch(calls),
        engine_finder=lambda name: "/usr/bin/" + name,
    )

    assert list(result.manifest.excluded_runs) == ["SRR902"]
    assert result.manifest.excluded_runs["SRR902"].startswith("not 16S")
    # the study is judged on what is left, and it passes
    assert result.passed is True
    assert result.manifest.exit_status == 0
    # only the 16S run reached the feature stages
    assert result.manifest.feature_table is not None
    assert (result.manifest.feature_table.features, result.manifest.feature_table.samples) == (1, 1)
    assert any("excluded as not 16S" in note for note in result.manifest.notes)


def test_a_study_where_every_run_is_not_16s_is_not_a_pass(tmp_path: Path) -> None:
    """Nothing left to release is not the same as a study that passed."""
    source = build_input(tmp_path, CALEDNA)
    result = pipeline.run_pipeline(source, tmp_path / "out", max_reads=200)

    assert list(result.manifest.excluded_runs) == ["SRR111"]
    assert result.passed is False
    assert result.manifest.exit_status == 1


def test_an_unreadable_file_excludes_its_run_not_the_study(tmp_path):
    """A public FASTQ is not always well formed, and one bad file must not kill a study.

    Measured: vsearch refused a file with "Invalid line 196844 in FASTQ file: Sequence and
    quality lines must be equally long" during the calibration, and that exception used to
    travel out of the worker pool and end the whole task.
    """
    root = tmp_path / "PRJNA999999"
    root.mkdir()
    shutil.copy(MOCK, root / "SRR901.fastq.gz")
    (root / "SRR902.fastq.gz").write_bytes(b"this is not a gzip file at all")

    result = pipeline.run_pipeline(root, tmp_path / "out", max_reads=200)

    assert "SRR902" in result.manifest.excluded_runs
    assert "could not be read" in result.manifest.excluded_runs["SRR902"]
    assert "SRR901" in result.manifest.verdicts          # the study was still processed
    assert result.manifest.exit_status == 0
