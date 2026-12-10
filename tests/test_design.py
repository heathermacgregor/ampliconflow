from ampliconflow.enrich.design import parse_label, derive


def test_a_compost_rate_label_is_read():
    d = parse_label("S1", "A.2A_10MSWC_10_NO")
    assert d.group == "10MSWC" and d.amendment == "municipal solid waste compost" and d.rate == "10%"
    assert d.replicate == "2A"


def test_a_biochar_label_does_not_read_as_compost():
    d = parse_label("S2", "A.3F_10BCH_NO_10")
    assert d.group == "10BCH" and d.amendment == "biochar"


def test_a_control_label_is_a_group():
    d = parse_label("S3", "A.1E_CTL_NO_NO")
    assert d.group == "CTL" and d.amendment == "control" and d.rate is None


def test_a_coded_group_still_resolves():
    d = parse_label("S4", "T3_biochar_high")
    assert d.group in ("T3", "biochar")


def test_an_unreadable_label_reports_no_design():
    d = parse_label("S5", "sample_001")
    assert d.group is None


def test_coverage_counts_the_unparsed():
    r = derive({"a": "A.1E_CTL_NO_NO", "b": "A.2A_10MSWC_10_NO", "c": "sample_001"})
    assert len(r["groups"]) == 2 and r["unparsed"] == ["c"]
    assert 0.6 < r["coverage"] < 0.7
