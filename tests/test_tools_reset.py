"""The Lawrencium reset script: clearing a previous batch before a restart."""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

RESET = Path(__file__).resolve().parent.parent / "tools" / "lawrencium-reset.sh"


def _tree(tmp_path: Path) -> tuple[Path, Path, Path]:
    runs = tmp_path / "runs"
    releases = tmp_path / "releases"
    locks = tmp_path / "locks"
    study = runs / "PRJTEST1"
    (study / "qc").mkdir(parents=True)
    (study / "SRR1.fastq.gz").write_text("reads")
    (study / "qc" / "SRR1.json").write_text("{}")
    (study / "manifest.json").write_text("{}")
    reads_only = runs / "PRJTEST2"
    reads_only.mkdir()
    (reads_only / "SRR2.fastq.gz").write_text("reads")
    (releases / "PRJTEST1-20260915").mkdir(parents=True)
    (releases / "PRJTEST1-20260915" / "manifest.json").write_text("{}")
    (locks / "PRJTEST1").mkdir(parents=True)
    (locks / "PRJTEST1" / "owner").write_text("999999")
    return runs, releases, locks


def _run(tmp_path: Path, *args: str) -> subprocess.CompletedProcess[str]:
    runs, releases, locks = _tree(tmp_path)
    env = {
        **os.environ,
        "WORK": str(tmp_path),
        "RUNS_ROOT": str(runs),
        "RELEASES_ROOT": str(releases),
        "LOCKS_ROOT": str(locks),
    }
    return subprocess.run(
        ["bash", str(RESET), *args], env=env, capture_output=True, text=True, check=True
    )


def test_plan_mode_changes_nothing(tmp_path: Path) -> None:
    result = _run(tmp_path)

    assert "quarantine release: PRJTEST1-20260915" in result.stdout
    assert "plan only" in result.stdout
    # nothing was touched
    assert (tmp_path / "releases" / "PRJTEST1-20260915").is_dir()
    assert (tmp_path / "runs" / "PRJTEST1" / "qc").is_dir()
    assert (tmp_path / "runs" / "PRJTEST1" / "manifest.json").is_file()


def test_a_restart_quarantines_old_outputs_and_keeps_the_reads(tmp_path: Path) -> None:
    result = _run(tmp_path, "--yes")

    assert "these studies will be processed again" in result.stdout
    # the release moved aside, so the array no longer skips the study
    assert not (tmp_path / "releases" / "PRJTEST1-20260915").exists()
    stale_releases = list((tmp_path / "releases").glob("_stale-*/PRJTEST1-20260915"))
    assert len(stale_releases) == 1
    # the cached call and table moved aside, so the new code recomputes them
    study = tmp_path / "runs" / "PRJTEST1"
    assert not (study / "qc").exists() and not (study / "manifest.json").exists()
    stale_runs = list((tmp_path / "runs").glob("_stale-*/PRJTEST1"))
    assert len(stale_runs) == 1 and (stale_runs[0] / "qc").is_dir()
    # the download stays: a rerun does not go back to ENA
    assert (study / "SRR1.fastq.gz").is_file()
    # a study with no outputs is left alone
    assert (tmp_path / "runs" / "PRJTEST2" / "SRR2.fastq.gz").is_file()
    # a lock whose owner is nowhere is not touched when slurm cannot be asked
    assert (tmp_path / "locks" / "PRJTEST1" / "owner").is_file()
