"""Tests for the taxonomy reference layer (offline; no network)."""

from __future__ import annotations

import io
import tarfile
from pathlib import Path

import pytest
from click.testing import CliRunner

from ampliconflow.cli import main
from ampliconflow.errors import ConfigError
from ampliconflow.refs import taxonomy

SEQS = ">AY1\nACGTACGT\n>AY2\nACGAACGA\n"
TAXA = (
    "Feature ID\tTaxon\n"
    "AY1\tk__Bacteria; p__Firmicutes; g__Bacillus\n"
    "AY2\tk__Bacteria; p__Actinobacteria\n"
)


def _write(tmp_path: Path, name: str, content: str) -> Path:
    path = tmp_path / name
    path.write_text(content)
    return path


def test_resolve_accepts_a_path(tmp_path: Path) -> None:
    ref = _write(tmp_path, "ref.fasta", ">x\nACGT\n")
    assert taxonomy.resolve(ref, tmp_path) == ref


def test_resolve_names_a_missing_known_reference(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="not present"):
        taxonomy.resolve("gsr-v4", tmp_path)


def test_resolve_rejects_unknown(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="not found"):
        taxonomy.resolve("nope", tmp_path)


def test_build_sintax_fasta_rewrites_the_taxonomy(tmp_path: Path) -> None:
    seqs = _write(tmp_path, "s.fasta", SEQS)
    taxa = _write(tmp_path, "t.txt", TAXA)
    dest = tmp_path / "out.fasta"
    assert taxonomy.build_sintax_fasta(seqs, taxa, dest) == 2
    assert ">AY1;tax=d:Bacteria,p:Firmicutes,g:Bacillus\nACGTACGT" in dest.read_text()


def test_identity_is_cached_in_a_sidecar(tmp_path: Path) -> None:
    ref = _write(tmp_path, "ref.fasta", ">x\nACGT\n")
    first = taxonomy.identity(ref)
    assert ref.with_name("ref.fasta.provenance.json").is_file()
    second = taxonomy.identity(ref)
    assert second["sha256"] == first["sha256"]
    assert second["identified_at"] == first["identified_at"]  # reused, not recomputed


def _tar_bytes() -> bytes:
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        for name, content in (
            ("GSR-DB_V4_cluster-1_seqs.fasta", SEQS),
            ("GSR-DB_V4_cluster-1_taxa.txt", TAXA),
        ):
            data = content.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return buffer.getvalue()


def test_fetch_builds_the_reference_and_skips_a_fresh_one(tmp_path: Path) -> None:
    calls: list[str] = []

    def opener(url: str, dest) -> None:
        calls.append(url)
        Path(dest).write_bytes(_tar_bytes())

    found = taxonomy.fetch("gsr-v4", tmp_path, opener=opener)
    dest = tmp_path / "refs" / "gsr-v4.sintax.fasta"
    assert dest.is_file() and ">AY1;tax=" in dest.read_text()
    assert found["sha256"] == taxonomy.identity(dest)["sha256"]
    assert len(calls) == 1

    taxonomy.fetch("gsr-v4", tmp_path, opener=opener)  # fresh, no rebuild
    assert len(calls) == 1
    taxonomy.fetch("gsr-v4", tmp_path, force=True, opener=opener)
    assert len(calls) == 2


def test_cli_lists_and_reports_status(tmp_path: Path) -> None:
    runner = CliRunner()
    listed = runner.invoke(main, ["refs", "taxonomy", "list"])
    assert listed.exit_code == 0, listed.output
    assert "gsr-v4" in listed.output
    status = runner.invoke(main, ["--root", str(tmp_path), "refs", "taxonomy", "status"])
    assert status.exit_code == 0, status.output
    assert "missing" in status.output
