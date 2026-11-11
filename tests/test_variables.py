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


def test_numbers_parse_and_ocr_damage_does_not():
    from ampliconflow.enrich.variables import parse_number

    assert parse_number("6.4") == 6.4
    assert parse_number("22 %") == 22.0
    assert parse_number("1.5e3") == 1500.0
    # the OCR errors seen on a scanned table: a decimal point read as a comma, a stray symbol
    assert parse_number("59,") is None
    assert parse_number("#18") is None
    assert parse_number("s3") is None


def test_a_column_counts_what_it_rejected():
    cols = ["pH"]
    rows = [["6.4"], ["5.9"], ["59,"], ["#18"]]
    found = variable_columns(cols, rows)
    assert found == [] or found[0].rejected >= 1


def test_uncertainties_and_units_parse():
    from ampliconflow.enrich.variables import parse_measurement

    pm = parse_measurement("6.4 ± 0.2")
    assert pm.value == 6.4 and pm.uncertainty == 0.2

    mg = parse_measurement("14.2 cmol/kg")
    assert mg.value == 14.2 and mg.unit == "cmol/kg"

    both = parse_measurement("18.5 ± 1.2 g/kg")
    assert (both.value, both.uncertainty, both.unit) == (18.5, 1.2, "g/kg")


def test_ambiguous_cells_do_not_parse():
    from ampliconflow.enrich.variables import parse_measurement

    for cell in ("6.4 ±", "± 0.2", "mg kg-1", "59,", "#18"):
        assert parse_measurement(cell) is None
