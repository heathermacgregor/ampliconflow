"""A sequences-only reference (MIDORI2 style) is kept as it stands, and carries its marker."""
import gzip

from ampliconflow.refs import taxonomy


def _tiny_gz_opener(url, dest):  # noqa: ANN001 - mirrors the injectable opener signature
    dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(dest, "wt") as handle:
        handle.write(">a\nACGTACGT\n>b\nTTTTGGGG\n")


def test_plain_layout_keeps_the_sequences_and_counts_them(tmp_path) -> None:
    payload = taxonomy.fetch(
        "midori2-co1",
        tmp_path,
        opener=_tiny_gz_opener,
        builder=lambda fasta, udb: None,
        build_udb=False,
    )
    assert payload["sequences"] == 2
    built = tmp_path / "refs" / "midori2-co1.fasta"
    assert built.is_file()
    assert ">a" in built.read_text()


def test_the_reference_names_its_marker() -> None:
    assert taxonomy.KNOWN["midori2-co1"].marker == "COI"
    assert taxonomy.KNOWN["midori2-co1"].needs == "sequences"
    assert taxonomy.KNOWN["gsr-full"].marker is None
