"""Tests for `ampflow setup` and the by-hand reference installer."""

from __future__ import annotations

import tarfile
from pathlib import Path

import pytest
from click.testing import CliRunner

from ampliconflow.cli import main
from ampliconflow.errors import ConfigError
from ampliconflow.refs import taxonomy

UNITE_FASTA = (
    ">Abrothallus_subhalei|MT153946|SH1227328.10FU|refs|k__Fungi;p__Ascomycota;c:Dothideomycetes;s__Abrothallus_subhalei\n"
    "ACGTACGTACGT\n"
)


def _tgz(tmp_path: Path) -> Path:
    fasta = tmp_path / "sh_general_release_dynamic_19.02.2025.fasta"
    fasta.write_text(UNITE_FASTA)
    archive = tmp_path / "sh_general_release_19.02.2025.tgz"
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(fasta, arcname=fasta.name)
    return archive


def test_references_for_marker_names_its_references() -> None:
    names = [r.name for r in taxonomy.references_for_marker("ITS")]
    assert names == ["unite"]
    assert taxonomy.references_for_marker("16S")
    with pytest.raises(ConfigError):
        taxonomy.references_for_marker("nope")


def test_install_manual_converts_a_unite_archive(tmp_path: Path) -> None:
    payload = taxonomy.install_manual("unite", _tgz(tmp_path), tmp_path / "root", build_udb=False)
    dest = tmp_path / "root" / "refs" / "unite.sintax.fasta"
    assert payload["sequences"] == 1
    header = dest.read_text().splitlines()[0]
    assert header.startswith(">Abrothallus_subhalei")
    assert "tax=d:Fungi,p:Ascomycota" in header and "s:Abrothallus_subhalei" in header


def test_install_manual_refuses_a_file_with_no_taxonomy(tmp_path: Path) -> None:
    bad = tmp_path / "bad.fasta"
    bad.write_text(">noid\nACGT\n")
    with pytest.raises(ConfigError):
        taxonomy.install_manual("unite", bad, tmp_path / "root", build_udb=False)
    assert not (tmp_path / "root" / "refs" / "unite.sintax.fasta").exists()


def test_setup_plan_lists_the_references_without_downloading(tmp_path: Path) -> None:
    result = CliRunner().invoke(
        main, ["--root", str(tmp_path), "setup", "--markers", "16S,ITS", "--plan"]
    )
    assert result.exit_code == 0, result.output
    assert "silva" in result.output and "gsr-full" in result.output
    assert "unite" in result.output and "no direct link" in result.output
    assert not (tmp_path / "refs").exists()


def test_setup_walks_through_unite_with_a_path(tmp_path: Path) -> None:
    archive = _tgz(tmp_path)
    # answer: 16S fetches skipped by --plan? no: markers ITS only, and the manual path prompt
    result = CliRunner().invoke(
        main,
        ["--root", str(tmp_path), "setup", "--markers", "ITS"],
        input=f"{archive}\n",
    )
    assert result.exit_code == 0, result.output
    assert "installed unite: 1 records" in result.output
    assert (tmp_path / "refs" / "unite.sintax.fasta").exists()
