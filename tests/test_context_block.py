from datetime import date
from ampliconflow.enrich.context_block import exceedance, month_window, Window


def test_a_month_becomes_its_whole_span():
    w = month_window("2023-08")
    assert (w.start, w.end) == (date(2023, 8, 1), date(2023, 8, 31))


def test_a_day_stays_a_day():
    w = month_window("2015-12-10")
    assert w.start == w.end == date(2015, 12, 10)


def test_december_month_ends_on_the_31st():
    w = month_window("2015-12")
    assert w.end == date(2015, 12, 31)


def test_preceding_window_is_the_ninety_days_before():
    w = month_window("2015-12-10").before(90)
    assert (w.end - w.start).days + 1 == 90
    assert w.end == date(2015, 12, 9)


def test_exceedance_needs_a_threshold():
    rows = exceedance([{"metal": "As", "value": 175, "unit": "mg/kg"}])
    assert rows[0]["status"] == "absent"


def test_exceedance_reports_the_ratio_and_band():
    rows = exceedance([{"metal": "Sb", "value": 21550, "unit": "mg/kg", "threshold": 50,
                        "basis": "Finnish guideline", "source": "paper, Table 2"}])
    assert rows[0]["status"] == "computed"
    assert rows[0]["ratio"] == 431.0 and rows[0]["band"] == "above guideline"


def test_below_threshold_is_not_flagged():
    rows = exceedance([{"metal": "Cu", "value": 20, "threshold": 100}])
    assert rows[0]["band"] == "below threshold"


def test_a_named_mine_is_reported_from_the_paper():
    from ampliconflow.enrich.context_block import human_activity
    text = ("The soil was taken from an abandoned antimony mine. Mining stopped in 1952. "
            "Spoil still contains high levels of antimony.")
    rows = human_activity(text)
    assert rows and any("mine" in r["activity"] for r in rows)
    assert all(r["source"] == "paper" for r in rows)


def test_no_activity_words_gives_nothing():
    from ampliconflow.enrich.context_block import human_activity
    assert human_activity("Soils were sampled and frozen.") == []
