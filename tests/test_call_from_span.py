"""The region call from anchored coordinates.

The fixtures are the measured PRJEB107172 and PRJEB101310 placements, with the per-reference
frame offsets that the real gsr-full trees carry (each reference sits at its own shift).
"""

from ampliconflow.qc.regionid import SPAN, call_from_span
from ampliconflow.qc.span import AlignedRead

# Two references whose motifs sit at a constant offset: refA is E. coli + 40, refB is
# E. coli + 20. Same placements, different frames, same answer once anchored.
INDEX = {
    "refA": {"341F": 381, "515F": 555, "806R": 826},
    "refB": {"341F": 361, "515F": 535, "806R": 806},
}


def _read(target, tstart, tend, query_length=301, identity=99.0):
    return AlignedRead(
        query=f"q{tstart}",
        identity=identity,
        length=tend - tstart,
        query_start=0,
        query_end=tend - tstart,
        target_start=tstart,
        target_end=tend,
        target=target,
        query_length=query_length,
    )


def _v3v4(n=30):
    """E. coli 341-642 forward and 506-806 reverse, on two differently framed references."""
    mate1 = [_read("refA", 381 + i % 3, 682 + i % 3) for i in range(n)]
    mate1 += [_read("refB", 361 + i % 3, 662 + i % 3) for i in range(n)]
    mate2 = [_read("refA", 546 + i % 3, 846 + i % 3) for i in range(n)]
    mate2 += [_read("refB", 526 + i % 3, 826 + i % 3) for i in range(n)]
    return mate1 + mate2


def test_a_v3_v4_library_is_called_from_the_anchored_span():
    call = call_from_span(_v3v4(), INDEX)
    assert call.region == "V3-V4" and call.source == SPAN and call.known
    assert call.confidence >= 0.9
    assert "covers V3-V4" in call.note


def test_the_reference_frame_does_not_change_the_answer():
    one = call_from_span(_v3v4(), INDEX)
    other = call_from_span(_v3v4(), {"refA": INDEX["refA"]})  # refB placements now unanchored
    assert one.region == other.region == "V3-V4"


def test_a_primer_trimmed_v4_read_is_called_not_refused():
    # 150 bp reads one primer past 515F, ending inside V4: only the primer-length tolerance
    # lets this pass, which is the point of not assuming the primer is still on the read
    placements = [_read("refA", 574 + i % 3, 724 + i % 3, query_length=150) for i in range(60)]
    call = call_from_span(placements, INDEX)
    assert call.region == "V4" and call.confidence >= 0.9


def test_short_local_matches_are_never_counted_as_placements():
    # the measured failure: 489 hits of about 25 bp at 100% identity, all at one reference's
    # 3' end. On their own they must be refused, not pooled into a span.
    tail = [
        AlignedRead(
            query=f"t{i}",
            identity=100.0,
            length=25,
            query_start=0,
            query_end=25,
            target_start=1354,
            target_end=1379,
            target="refA",
            query_length=301,
        )
        for i in range(489)
    ]
    call = call_from_span(tail, INDEX)
    assert call.region is None and call.source == SPAN
    assert "cover less than" in call.note


def test_the_short_matches_cannot_move_a_good_span():
    call = call_from_span(_v3v4(30), INDEX)
    with_tail = call_from_span(
        _v3v4(30)
        + [
            AlignedRead(
                query=f"t{i}",
                identity=100.0,
                length=25,
                query_start=0,
                query_end=25,
                target_start=1354,
                target_end=1379,
                target="refA",
                query_length=301,
            )
            for i in range(489)
        ],
        INDEX,
    )
    assert call.region == with_tail.region == "V3-V4"
    assert call.note == with_tail.note  # the tail changed nothing


def test_a_hit_whose_reference_carries_no_motif_is_not_anchored():
    call = call_from_span([_read("refZ", 300, 601)], INDEX)
    assert call.region is None and call.source == SPAN
    assert "no placement could be anchored" in call.note


def test_a_span_that_covers_no_region_is_unknown_with_its_coordinates():
    # anchored to 341F but short: E. coli 341-460, which contains no whole V region
    call = call_from_span([_read("refA", 381, 500, query_length=120) for _ in range(60)], INDEX)
    assert call.region is None
    assert "covers no V region" in call.note


def test_the_pipeline_reads_the_region_off_the_anchored_span(monkeypatch, tmp_path):
    # the primer call comes back unknown for most runs, so the pipeline has to be able to
    # take the region from the alignment coordinates instead
    from pathlib import Path

    from ampliconflow import pipeline
    from ampliconflow.qc import identity as identity_module

    # a reference that carries 341F at offset 300, its own frame
    (tmp_path / "ref.fasta").write_text(
        ">r1\n" + "A" * 300 + "CCTACGGGAGGCAGCAG" + "T" * 500 + "\n"
    )
    udb = tmp_path / "ref.udb"
    udb.write_text("placeholder")
    reads = tmp_path / "merged.fastq"
    reads.write_text("@r\nACGT\n+\nIIII\n")

    def fake_alignment(path, *, udb, min_identity, max_reads, threads, keep_uc=None, **kwargs):
        # a 465 bp amplicon at reference 300..765, which anchors to E. coli 341..806
        # a floor's worth of placements, all one amplicon
        Path(keep_uc).write_text(
            "".join(f"H\t1\t465\t99.0\t+\t0\t0\t300I465M\tread{i}\tr1\n" for i in range(60))
        )
        return None

    monkeypatch.setattr(identity_module, "alignment_report", fake_alignment)

    call = pipeline._region_from_span(reads, udb=udb, min_identity=0.9, max_reads=2000, threads=1)

    assert call.region == "V3-V4"
    assert call.source == SPAN


def test_a_thin_region_call_is_unknown_not_a_label():
    """A handful of placements is not evidence for a region."""
    call = call_from_span([_read("refA", 381 + i, 682 + i) for i in range(5)], INDEX)

    assert call.region is None
    assert "only 5 placement" in call.note
