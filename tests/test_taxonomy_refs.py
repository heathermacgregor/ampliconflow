"""Tests for the taxonomy reference layer (offline; no network)."""

from __future__ import annotations

import io
import json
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


def test_fetch_builds_a_udb_when_a_builder_is_given(tmp_path: Path) -> None:
    def opener(url: str, dest) -> None:
        Path(dest).write_bytes(_tar_bytes())

    built: list[tuple[str, str]] = []

    def builder(fasta, udb) -> None:
        built.append((Path(fasta).name, Path(udb).name))
        Path(udb).write_bytes(b"udb")

    found = taxonomy.fetch("gsr-v4", tmp_path, opener=opener, builder=builder)
    udb = tmp_path / "refs" / "gsr-v4.sintax.udb"
    assert udb.is_file()
    assert built == [("gsr-v4.sintax.fasta", "gsr-v4.sintax.udb")]
    fasta = tmp_path / "refs" / "gsr-v4.sintax.fasta"
    # The reference's own identity is the sintax FASTA's. The UDB is a derived speedup, so its
    # hash is recorded under its own field: a release's reference hash must not depend on
    # whether vsearch happened to build one (this test used to pin the UDB hash as the
    # reference's, which is what the fresh path never did).
    assert found["sha256"] == taxonomy.identity(fasta)["sha256"]
    assert found["udb_sha256"] == taxonomy.identity(udb)["sha256"]
    assert taxonomy.resolve("gsr-v4", tmp_path) == udb  # the udb is preferred


def test_fetch_can_skip_the_udb(tmp_path: Path) -> None:
    def opener(url: str, dest) -> None:
        Path(dest).write_bytes(_tar_bytes())

    taxonomy.fetch("gsr-v4", tmp_path, opener=opener, build_udb=False)
    assert not (tmp_path / "refs" / "gsr-v4.sintax.udb").exists()
    assert taxonomy.resolve("gsr-v4", tmp_path).name.endswith(".sintax.fasta")


nl = chr(10)


def test_known_includes_silva_and_gtdb() -> None:
    names = set(taxonomy.KNOWN)
    assert {"gsr-v4", "silva", "gtdb"} <= names
    assert taxonomy.KNOWN["silva"].layout == "inline"
    assert taxonomy.KNOWN["silva"].ranked == "positional"
    assert taxonomy.KNOWN["gtdb"].ranked == "prefixed"


def test_build_inline_sintax_positional(tmp_path: Path) -> None:
    source = tmp_path / "silva.fasta"
    source.write_text(
        nl.join([">AY1 Bacteria;Firmicutes;Bacilli;Orderales;Fam;Genus;Species", "ACGT", ""])
    )
    dest = tmp_path / "out.fasta"
    assert taxonomy.build_inline_sintax_fasta(source, dest, ranked="positional") == 1
    expected = ">AY1;tax=d:Bacteria,p:Firmicutes,c:Bacilli,o:Orderales,f:Fam,g:Genus,s:Species"
    assert dest.read_text() == nl.join([expected, "ACGT", ""])


def test_build_inline_sintax_prefixed_strips_the_locus_tag(tmp_path: Path) -> None:
    source = tmp_path / "gtdb.fasta"
    source.write_text(
        nl.join(
            [
                ">RS_GCF_1 d__Bacteria;p__Pseudomonadota;g__Hydrogenophaga [locus_tag=NZ_X.1]",
                "ACGT",
                "",
            ]
        )
    )
    dest = tmp_path / "out.fasta"
    taxonomy.build_inline_sintax_fasta(source, dest, ranked="prefixed")
    assert dest.read_text() == nl.join(
        [">RS_GCF_1;tax=d:Bacteria,p:Pseudomonadota,g:Hydrogenophaga", "ACGT", ""]
    )


def test_fetch_inline_reference(tmp_path: Path) -> None:
    import gzip

    def opener(url: str, dest) -> None:
        body = nl.join([">AY1 Bacteria;Firmicutes;Bacilli", "ACGT", ""]).encode()
        Path(dest).write_bytes(gzip.compress(body))

    taxonomy.fetch("silva", tmp_path, opener=opener, build_udb=False)
    dest = tmp_path / "refs" / "silva-138.2.sintax.fasta"
    assert ";tax=d:Bacteria,p:Firmicutes,c:Bacilli" in dest.read_text()


def test_build_udb_uses_the_supported_vsearch_option(tmp_path: Path) -> None:
    calls: list[list[str]] = []

    def runner(argv: list[str]) -> tuple[int, str, str]:
        calls.append(argv)
        Path(argv[4]).write_bytes(b"udb")
        return 0, "", ""

    taxonomy.build_udb_file(tmp_path / "r.fasta", tmp_path / "r.udb", runner=runner)
    assert calls[0][1] == "--makeudb_usearch"


def test_fetch_tolerates_a_udb_failure_in_auto_mode(tmp_path: Path) -> None:
    from ampliconflow.errors import EngineError

    def opener(url: str, dest) -> None:
        Path(dest).write_bytes(_tar_bytes())

    def failing_builder(fasta, udb) -> None:
        raise EngineError("no")

    found = taxonomy.fetch("gsr-v4", tmp_path, opener=opener, builder=failing_builder)
    assert found is not None  # the FASTA still landed
    assert not (tmp_path / "refs" / "gsr-v4.sintax.udb").exists()


def test_fetch_surfaces_a_udb_failure_when_requested(tmp_path: Path) -> None:
    from ampliconflow.errors import EngineError

    def opener(url: str, dest) -> None:
        Path(dest).write_bytes(_tar_bytes())

    def failing_builder(fasta, udb) -> None:
        raise EngineError("no")

    with pytest.raises(EngineError):
        taxonomy.fetch("gsr-v4", tmp_path, opener=opener, builder=failing_builder, build_udb=True)


def _sequences_only_tar_bytes() -> bytes:
    """The real full-length archive: sequences only, and no taxonomy file at all."""
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        data = SEQS.encode()
        info = tarfile.TarInfo("GSR-DB_full-16S_filt_seqs.fasta")
        info.size = len(data)
        tar.addfile(info, io.BytesIO(data))
    return buffer.getvalue()


def test_a_sequences_only_reference_serves_the_identity_check(tmp_path: Path) -> None:
    """gsr-full publishes no taxonomy, and the identity check never reads one."""

    def opener(url: str, dest) -> None:
        Path(dest).write_bytes(_sequences_only_tar_bytes())

    taxonomy.fetch("gsr-full", tmp_path, opener=opener, build_udb=False)
    dest = tmp_path / "refs" / "gsr-full.fasta"
    assert dest.is_file()
    assert dest.read_text() == SEQS  # the sequences, untouched
    assert taxonomy.resolve("gsr-full", tmp_path) == dest
    provenance = json.loads((dest.parent / "gsr-full.fasta.provenance.json").read_text())
    assert provenance["sequences"] == 2 and provenance["source_url"].endswith(".tar.gz")


def test_a_sequences_only_archive_is_not_accepted_as_a_taxonomy_reference(tmp_path: Path) -> None:
    """A taxonomy stage must not silently run against a reference with no labels."""

    def opener(url: str, dest) -> None:
        Path(dest).write_bytes(_sequences_only_tar_bytes())

    with pytest.raises(ConfigError, match="no member matching"):
        taxonomy.fetch("gsr-v4", tmp_path, opener=opener, build_udb=False)

def test_spaces_in_a_rank_name_do_not_reach_the_fasta_header(tmp_path: Path) -> None:
    """vsearch reads a header up to the first space, so a spaced name loses its tail."""
    source = tmp_path / "silva.fasta"
    source.write_text(
        nl.join(
            [
                ">AY1 Bacteria;Verrucomicrobiota;Verrucomicrobiia;Chthoniobacterales;"
                "Chthoniobacteraceae;Candidatus Xiphinematobacter;uncultured bacterium",
                "ACGT",
                "",
            ]
        )
    )
    dest = tmp_path / "out.fasta"
    taxonomy.build_inline_sintax_fasta(source, dest, ranked="positional")
    header = dest.read_text().splitlines()[0]
    assert " " not in header
    assert header.endswith(
        "g:Candidatus_Xiphinematobacter,s:uncultured_bacterium"
    )
