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

# Real `vsearch --usearch_global --uc` output: a CIGAR, not the numeric columns USEARCH writes.
UC = (
    "H\t77429\t251\t100.0\t+\t0\t0\t471I251M664I\tERR15757065.3\t340077\n"
    "N\t*\t*\t*\t.\t*\t*\t*\tERR15757065.6\t*\n"
)


def _read(query, tstart, tend, qstart=0, qend=250, identity=99.0):
    return AlignedRead(query=query, identity=identity, length=qend - qstart,
                       query_start=qstart, query_end=qend,
                       target_start=tstart, target_end=tend)


def test_uc_hits_are_parsed_with_their_coordinates():
    placed = parse_uc(UC)
    assert [item.query for item in placed] == ["ERR15757065.3"]     # the N record is skipped
    assert placed[0].target_start == 471 and placed[0].target_end == 722
    assert placed[0].query_start == 0 and placed[0].query_end == 251
    assert placed[0].identity == 100.0 and placed[0].length == 251


def test_the_cigar_frame_is_the_measured_one():
    # Measured on thar: a 251 bp read sitting at 0-based offset 481 of a 1,483 bp reference
    # returns `481I251M751I`, so a leading I run is the reference start and the span is 0-based.
    placed = parse_uc("H\t0\t251\t100.0\t+\t0\t0\t481I251M751I\tread\tX96497\n")
    assert placed[0].target_start == 481 and placed[0].target_end == 732
    assert placed[0].query_start == 0 and placed[0].query_end == 251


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


def test_the_target_label_and_query_length_are_kept_for_anchoring():
    # both are needed downstream: the label to look up the reference's own frame, the query
    # length to drop a hit that covers too little of its read
    placed = parse_uc(UC)
    assert placed[0].target == "340077"
    assert placed[0].query_length == 251
    assert placed[0].length == 251                      # a full-length hit
