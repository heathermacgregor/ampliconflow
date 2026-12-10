"""Tests for the release-tree builder: tip sanitisation, duplicates and the size cap."""

import gzip

from ampliconflow.release_tree import MAX_TIPS, _prepare, _sequence_file


def _write_fasta(path, headers):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8") as handle:
        for header in headers:
            handle.write(f">{header}\nACGTACGTACGT\n")


def test_colon_separated_names_are_made_unique(tmp_path):
    source = tmp_path / "seqs.fasta.gz"
    _write_fasta(source, ["16s-region-unknown:ASV_1", "16s-region-unknown:ASV_2",
                          "16s-region-unknown:ASV_3"])
    target = tmp_path / "out.fa"
    tips, duplicates = _prepare(source, target)
    assert tips == 3
    assert duplicates == 0, "sanitised names must not collide"
    names = [line[1:].strip() for line in target.read_text().splitlines() if line.startswith(">")]
    assert len(set(names)) == 3
    assert all(":" not in name for name in names)


def test_duplicate_identifiers_are_counted(tmp_path):
    source = tmp_path / "dupes.fasta"
    _write_fasta(source, ["ASV_1", "ASV_1", "ASV_2"])
    tips, duplicates = _prepare(source, tmp_path / "out.fa")
    assert tips == 3
    assert duplicates == 1


def test_sequence_file_prefers_fasta(tmp_path):
    (tmp_path / "sequences").mkdir()
    _write_fasta(tmp_path / "sequences" / "study.fasta.gz", ["ASV_1"])
    chosen = _sequence_file(tmp_path)
    assert chosen is not None
    assert chosen.name == "study.fasta.gz"
    assert MAX_TIPS >= 1000
