from ampliconflow.enrich.sites import build


def test_one_site_is_named_not_counted():
    card = build([(35.98, 7.19)], place="Djebel Hammimat")
    assert card.count == 1 and card.pattern == "single"
    assert "Djebel Hammimat" in card.headline()


def test_nearby_points_are_plots():
    card = build([(35.98, 7.19), (35.99, 7.21), (36.00, 7.18)])
    assert card.pattern == "plots" and card.count == 3
    assert card.spread_km is not None and card.spread_km < 400


def test_distant_points_are_a_grid():
    card = build([(35.98, 7.19), (48.85, 2.35)])
    assert card.pattern == "grid"


def test_duplicates_are_one_site():
    card = build([(35.98, 7.19), (35.9801, 7.1902)])
    assert card.count == 1


def test_trace_is_stated_in_words():
    card = build([(1.0, 2.0)], trace="paper")
    assert card.trace_label == "stated in the paper for the study site"


def test_a_wide_spread_is_recorded_as_a_design_not_a_fault():
    card = build([(-27.48, 153.40), (47.39, -122.26), (53.9, -166.53)])
    assert card.pattern == "multi-region"
    assert card.warning and "multi-region design" in card.warning
    assert "submitter" not in card.warning and "likely" not in card.warning


def test_regions_group_points_within_a_thousand_km():
    from ampliconflow.enrich.sites import regions
    pts = [(-27.48, 153.40), (47.39, -122.26), (48.2, -122.5), (53.9, -166.53)]
    groups = regions(pts)
    assert len(groups) == 3
    assert sorted(len(g) for g in groups) == [1, 1, 2]
