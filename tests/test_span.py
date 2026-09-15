"""Reading a library's span off the alignment coordinates.

The fixture spans are the real amplicons: V4 sits near 515-806, V3-V4 near 341-806 on the
E. coli numbering the region table uses.
"""

from ampliconflow.qc.span import (
    AlignedRead,
    compare_trims,
    parse_uc,
    span_report,
    trim_consistency,
)

UC = (
    "H\tq1\tt1\t99.2\t250\t2\t0\t0\t250\t515\t765\t1e-90\t400\n"
    "H\tq2\tt2\t98.8\t250\t3\t0\t0\t250\t516\t766\t1e-88\t398\n"
    "N\tq3\t*\t*\t*\t*\t*\t*\t*\t*\t*\t*\t*\n"
)


def _read(query, tstart, tend, qstart=0, qend=250, identity=99.0):
    return AlignedRead(query=query, identity=identity, length=qend - qstart,
                       query_start=qstart, query_end=qend,
                       target_start=tstart, target_end=tend)


def test_uc_hits_are_parsed_with_their_coordinates():
    placed = parse_uc(UC)
    assert [item.query for item in placed] == ["q1", "q2"]          # the N record is skipped
    assert placed[0].target_start == 515 and placed[0].target_end == 765
    assert placed[0].identity == 99.2 and placed[0].length == 250


def test_a_tight_span_is_reported_as_consistent_and_named():
    # a tight fixture: every read within 5 bp of the others, as a clean amplicon should be
    report = span_report([_read(f"q{i}", 515 + (i % 3), 765 + (i % 3)) for i in range(20)])
    assert report.consistent is True
    assert report.median_start == 516 and report.median_end == 766
    assert report.start_spread <= 20
    assert "V4" in report.regions
    assert "of aligned reads sit within" in report.note


def test_a_ragged_span_is_not_consistent():
    aligned = [_read(f"q{i}", 500 + i * 40, 750 + i * 40) for i in range(20)]
    report = span_report(aligned)
    assert report.consistent is False
    assert report.start_spread > 100                       # the spread says why


def test_no_alignment_says_so_instead_of_inventing_a_span():
    report = span_report([])
    assert report.aligned == 0 and report.median_start is None
    assert report.consistent is False and "no read aligned" in report.note


def test_the_reads_are_examined_too_not_just_the_hits():
    report = span_report([_read("q1", 515, 765)], reads=100)
    assert report.reads == 100 and report.aligned == 1     # the misses are kept in the count


def test_trimming_is_judged_by_where_reads_begin_inside_themselves():
    ragged = trim_consistency([_read(f"q{i}", 515, 765, qstart=i * 3, qend=250) for i in range(20)])
    assert ragged.consistent is False
    trimmed = trim_consistency([_read(f"q{i}", 519, 765, qstart=0, qend=246) for i in range(20)])
    assert trimmed.consistent is True
    assert trimmed.median_start == 0                        # every read now begins at its own 0


def test_compare_trims_says_whether_the_trim_helped():
    before = trim_consistency([_read(f"q{i}", 515, 765, qstart=i * 4, qend=254) for i in range(20)])
    after = trim_consistency([_read(f"q{i}", 519, 765, qstart=0, qend=246) for i in range(20)])
    payload = compare_trims(before, after)
    assert payload["became_consistent"] is True
    assert payload["still_ragged"] is False
    assert payload["query_start_spread"] == [before.start_spread, after.start_spread]
