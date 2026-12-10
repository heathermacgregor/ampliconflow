from ampliconflow.enrich.sanity import (
    coordinates_plausible, counts_match, environment_matches_samples, quote_present, summarise,
)


def test_a_soil_claim_on_marine_samples_fails():
    result = environment_matches_samples("soil", ["marine", "other"],
                                         title="sea stars and their microbiome")
    assert result["status"] == "fail"


def test_a_matching_claim_passes():
    assert environment_matches_samples("soil", ["soil"], title="soil profiles")["status"] == "pass"


def test_no_claim_is_absent_not_a_pass():
    assert environment_matches_samples(None, ["soil"])["status"] == "absent"


def test_null_island_is_implausible():
    assert coordinates_plausible([(0.0, 0.0)])["status"] == "fail"
    assert coordinates_plausible([(35.97, 7.18)])["status"] == "pass"


def test_a_total_must_equal_its_samples():
    assert counts_match(100, [40, 60])["status"] == "pass"
    assert counts_match(100, [40, 30])["status"] == "fail"


def test_a_quote_must_be_in_the_text():
    assert quote_present("soil pH was measured", "Briefly, soil pH was measured in water.")["status"] == "pass"
    assert quote_present("soil pH was measured", "Nothing like it here.")["status"] == "fail"


def test_summary_counts_statuses():
    s = summarise([{"status": "pass"}, {"status": "fail"}, {"status": "absent"}])
    assert (s["pass"], s["fail"], s["absent"], s["total"]) == (1, 1, 1, 3)
