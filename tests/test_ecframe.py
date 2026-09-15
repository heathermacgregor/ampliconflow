"""Anchoring alignment coordinates into the E. coli frame.

The offsets in these tests are the measured ones: a reference that carries 341F at 300 is
the real gsr-full situation, where the motif sits wherever the reference happens to start.
"""

from ampliconflow.qc.ecframe import (
    PRIMER_MOTIFS,
    anchor,
    build_index,
    ensure_index_for,
    index_path,
    motif_offset,
    reference_fasta,
)

MOTIFS = {"341F": ("CCTACGGGNGGCWGCAG", 341), "806R": ("ATTAGAWACCCBNGTAGTCC", 786)}


def _fasta(tmp_path, entries):
    path = tmp_path / "refs.fasta"
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in entries))
    return path


def test_a_motif_offset_is_found_and_an_absent_one_is_not():
    sequence = "A" * 100 + "CCTACGGGAGGCAGCAG" + "T" * 50
    assert motif_offset(sequence, "CCTACGGGNGGCWGCAG") == 100
    assert motif_offset(sequence, "ATTAGAWACCCBNGTAGTCC") is None


def test_build_index_reads_every_reference(tmp_path):
    fasta = _fasta(tmp_path, [("refA", "A" * 300 + "CCTACGGGAGGCAGCAG" + "T" * 100)])
    index = build_index(fasta, MOTIFS)
    assert index["refA"]["341F"] == 300
    assert index["refA"]["806R"] is None


def test_the_index_is_cached_beside_the_fasta(tmp_path):
    fasta = _fasta(tmp_path, [("refA", "A" * 10 + "CCTACGGGAGGCAGCAG")])
    assert index_path(fasta).name == "refs.fasta.frames.json.gz"


def test_a_motif_inside_the_placement_moves_the_whole_span():
    # 341F sits at reference 300 and the placement starts there, so it is the read's primer.
    start, end = anchor(300, 601, {"341F": 300}, motifs=MOTIFS)
    assert (start, end) == (341, 642)


def test_a_trimmed_primer_still_anchors_within_the_slack():
    # The primer was removed, so the placement starts 20 bp after the motif. One primer
    # length of slack keeps the read in the same frame instead of discarding it.
    start, end = anchor(320, 621, {"341F": 300}, motifs=MOTIFS)
    assert (start, end) == (361, 662)


def test_a_motif_further_away_than_the_slack_is_refused_not_guessed():
    assert anchor(900, 1201, {"341F": 300}, motifs=MOTIFS) is None


def test_the_motif_nearest_an_edge_decides_the_shift():
    # Both motifs are present. 806R sits 19 bp inside the placement's end (the read still
    # carries its primer); 341F is 308 bp away. Measured on PRJEB107172 this is the R2 case,
    # and it anchors the read's end to E. coli 805, the 806R terminus.
    start, end = anchor(408, 709, {"341F": 100, "806R": 690}, motifs=MOTIFS)
    assert (start, end) == (504, 805)


def test_the_production_motif_table_is_the_three_measured_anchors():
    assert set(PRIMER_MOTIFS) == {"341F", "515F", "806R"}
    assert PRIMER_MOTIFS["806R"][1] == 786


def test_a_udb_maps_to_the_fasta_beside_it(tmp_path):
    fasta = _fasta(tmp_path, [("refA", "A" * 10 + "CCTACGGGAGGCAGCAG")])
    udb = tmp_path / "refs.udb"
    udb.write_text("placeholder")
    assert reference_fasta(udb) == fasta


def test_a_udb_without_a_fasta_has_no_index(tmp_path):
    udb = tmp_path / "lonely.udb"
    udb.write_text("placeholder")
    assert reference_fasta(udb) is None
    assert ensure_index_for(udb) is None


def test_a_fasta_handed_over_as_the_reference_is_used_directly(tmp_path):
    # the batch resolves "the identity reference" to whichever file it finds, so a fasta
    # path has to work, or the span call comes back empty for no visible reason
    fasta = _fasta(tmp_path, [("refA", "A" * 10 + "CCTACGGGAGGCAGCAG")])
    assert reference_fasta(fasta) == fasta
    assert ensure_index_for(fasta)["refA"]["341F"] == 10
