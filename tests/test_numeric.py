from ampliconflow.enrich.numeric import series, violin_path


def test_metres_parse_and_words_are_counted_not_dropped():
    s = series("depth", ["24 m", "30 m", "35 m", "37 m", "30 m", "24 m", "Subtidal"])
    assert s.n == 6 and s.unparsed == ["Subtidal"]


def test_a_range_string_is_not_read_as_its_first_number():
    assert series("depth", ["5-20cm"] * 6) is None


def test_statistics_are_what_the_label_claims():
    s = series("x", [1, 2, 3, 4, 5])
    assert s.median == 3 and s.mean == 3 and s.sd == 1.5811 or round(s.sd, 3) == 1.581


def test_too_few_values_makes_no_violin():
    assert series("x", [1, 2, 3]) is None


def test_violin_path_is_a_closed_shape_of_the_right_width():
    s = series("x", list(range(30)))
    path = violin_path(s, width=120, height=40)
    assert path.startswith("M ") and path.endswith(" Z")
    xs = [float(p.split(",")[0]) for p in path[2:-2].split(" L ")]
    assert min(xs) >= 0 and max(xs) <= 120


def test_flat_series_has_no_shape():
    assert violin_path(series("x", [7] * 10)) == ""
