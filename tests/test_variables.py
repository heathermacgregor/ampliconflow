from ampliconflow.enrich.variables import canon, unit_of, variable_columns


def test_synonyms_map_to_one_variable():
    for header in ("SOC", "TOC", "organic carbon", "C org", "organic C (g/kg)"):
        assert canon(header) == "organic carbon"


def test_a_column_that_is_not_a_variable_is_ignored():
    assert canon("sample id") is None
    assert canon("OTU count") is None


def test_unit_is_read_from_the_header():
    assert unit_of("pH (H2O)") == "H2O"
    assert unit_of("Clay (%)") == "%"
    assert unit_of("SOC") is None


def test_variable_columns_need_numeric_values():
    cols = ["Sample", "pH (H2O)", "Clay (%)", "Note"]
    rows = [["A", "5.1", "22", "x"], ["B", "6.4", "31", "y"], ["C", "7.0", "18", "z"]]
    found = {c.variable: c for c in variable_columns(cols, rows)}
    assert set(found) == {"pH", "clay"}
    assert found["clay"].unit == "%" and found["clay"].values[0] == "22"


def test_a_text_column_is_not_mistaken_for_a_variable():
    cols = ["pH"]
    rows = [["low"], ["high"], ["medium"]]
    assert variable_columns(cols, rows) == []
