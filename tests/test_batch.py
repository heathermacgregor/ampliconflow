"""Tests for the batch emitter and the release-depth knob."""

import os

import pytest

from ampliconflow.batch import emit, read_studies
from ampliconflow.presets import resolve
from ampliconflow.qc import trim


def test_read_studies_drops_blanks_and_comments(tmp_path):
    path = tmp_path / "studies.txt"
    path.write_text("PRJEB1\n\n# a comment\nPRJEB2  # trailing\n PRJEB3 \n")
    assert read_studies(path) == ["PRJEB1", "PRJEB2", "PRJEB3"]

    empty = tmp_path / "empty.txt"
    empty.write_text("# nothing\n\n")
    with pytest.raises(ValueError):
        read_studies(empty)


def test_emit_writes_a_job_array(tmp_path):
    paths = emit(
        ["PRJEB1", "PRJEB2", "PRJEB3"],
        tmp_path / "batch",
        runs_root=tmp_path / "runs",
        releases_root=tmp_path / "releases",
        site_dir=tmp_path / "site",
        partition="lr6",
        concurrency=2,
        threads=4,
        jobs=4,
    )
    assert set(paths) == {"studies", "worker", "submit"}
    assert paths["studies"].read_text() == "PRJEB1\nPRJEB2\nPRJEB3\n"

    submit = paths["submit"].read_text()
    assert "--array=0-2%2" in submit
    assert "--cpus-per-task=16" in submit
    assert "--partition=lr6" in submit
    assert os.access(paths["submit"], os.X_OK)

    worker = paths["worker"].read_text()
    assert paths["worker"].read_text().count("ampflow run --source ena") == 1
    assert "ampflow publish" in worker
    assert f"--site {tmp_path / 'site'}" in worker
    assert 'mkdir "$LOCK"' in worker
    assert "already released" in worker
    # The count table is kept: only the bulky intermediates are dropped, so a run directory
    # stays re-publishable after a publish-side change.
    assert 'rm -rf "$RUNDIR"/reads "$RUNDIR"/trimmed "$RUNDIR"/merged' in worker
    assert '"$RUNDIR"/table' not in worker
    # Strict: the bulk goes on every exit path, not only after a successful publish, so a
    # refused or failed study does not leave its reads, trimmed and merged on scratch.
    assert "trap cleanup EXIT" in worker
    # Exactly one exit trap. A second `trap ... EXIT` overrides the first, and the temp-dir
    # fallback used to do exactly that, which silently dropped the lock removal.
    assert worker.count("trap ") == 1
    assert worker.index('mkdir "$LOCK"') < worker.index("trap cleanup EXIT")
    assert worker.index("trap cleanup EXIT") < worker.index("ampflow run --source ena")
    assert 'CLEANUP_TMP="$TMP_ROOT"' in worker


def test_emit_shares_locks_and_logs_and_bounds_the_enrich(tmp_path):
    """Two arrays (short studies and long ones) share one lock dir and one log dir, and the
    per-task enrich lookup is killed after enrich_timeout seconds."""
    paths = emit(
        ["PRJEB1", "PRJEB2"],
        tmp_path / "batch",
        runs_root=tmp_path / "runs",
        releases_root=tmp_path / "releases",
        locks_dir=tmp_path / "shared" / "locks",
        logs_dir=tmp_path / "shared" / "logs",
        enrich_timeout=900,
        job_name="ampflow-batch-small",
    )
    worker = paths["worker"].read_text()
    assert f'LOCK={tmp_path / "shared" / "locks"}/"$ACC"' in worker
    assert "timeout -k 60 900 ampflow enrich publications" in worker
    submit = paths["submit"].read_text()
    assert "#SBATCH --job-name=ampflow-batch-small" in submit
    assert f"#SBATCH --output={tmp_path / 'shared' / 'logs'}/%A_%a.out" in submit
    # the out dir is still created even when the shared dirs live elsewhere
    assert (tmp_path / "batch" / "studies.txt").is_file()


def test_slurm_allocation_drives_the_preset(monkeypatch):
    monkeypatch.setenv("SLURM_CPUS_ON_NODE", "32")
    preset = resolve("auto")
    assert preset.settings["threads"] * preset.settings["jobs"] <= 32
    assert preset.settings["jobs"] > 1


def test_trim_table_depth_is_separate_from_sampling(tmp_path):
    source = tmp_path / "reads.fastq"
    source.write_text("".join(f"@r{index}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n" for index in range(10)))
    out = tmp_path / "trimmed.fastq"

    stats = trim.trim_file(source, out, write_max_reads=4)

    assert stats.reads == 4
    assert out.read_text().count("@") == 4


def test_emit_carries_the_dada2_rscript_into_the_worker(tmp_path):
    paths = emit(
        ["PRJEB1"],
        tmp_path / "batch",
        runs_root=tmp_path / "runs",
        releases_root=tmp_path / "releases",
        engine="dada2",
        dada2_rscript="/opt/envs/dada2/bin/Rscript",
    )
    worker = paths["worker"].read_text()
    assert "export AMPFLOW_DADA2_RSCRIPT=/opt/envs/dada2/bin/Rscript" in worker
    assert "--engine dada2" in worker


def test_emit_without_dada2_has_no_export(tmp_path):
    paths = emit(
        ["PRJEB1"], tmp_path / "batch", runs_root=tmp_path / "runs", releases_root=tmp_path / "rel"
    )
    assert "AMPFLOW_DADA2_RSCRIPT" not in paths["worker"].read_text()
