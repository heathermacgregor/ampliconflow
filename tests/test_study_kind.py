from ampliconflow.enrich.study_kind import classify


def test_a_mesocosm_with_amendments_is_an_amendment_trial():
    kind = classify(title="Promoting the recovery of soil health in As and Sb-polluted soils: new evidence from the biochar-compost option",
                    protocol={"mesocosm_count": {"value": "21 mesocosms"},
                              "incubation_duration": {"value": "incubated for a total 6 months"}},
                    samples=[{"lat": "35.9", "lon": "7.1"}])
    assert kind.kind == "experimental-mesocosm"
    assert kind.subtype == "amendment trial"


def test_a_survey_with_coordinates_is_observational_field():
    kind = classify(title="Soil bacterial communities across France",
                    protocol={"sampling_depth": {"value": "0-30 cm"}},
                    samples=[{"lat": "1", "lon": "2"}])
    assert kind.kind == "observational-field"
    assert "coordinates" in kind.present


def test_missing_design_fields_are_reported():
    kind = classify(title="Soil profiles", protocol={}, samples=[{"lat": "1", "lon": "2"}])
    assert kind.kind == "observational-field"
    assert "sample_count" in kind.missing


def test_a_host_study_is_not_a_soil_study():
    kind = classify(title="The microbial landscape of sea stars", protocol={}, samples=[])
    assert kind.kind == "host-associated"
