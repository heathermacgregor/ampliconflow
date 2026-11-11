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
    found = {c.variable: c for c in variable_columns(cols, rows) if c.known}
    assert set(found) == {"pH", "clay"}
    assert found["clay"].unit == "%" and found["clay"].values[0] == "22"


def test_a_text_column_is_not_mistaken_for_a_variable():
    cols = ["pH"]
    rows = [["low"], ["high"], ["medium"]]
    found = variable_columns(cols, rows)
    assert found and all(not c.known for c in found)
    assert found[0].kind == "label"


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
    rows = [["6.4"], ["5.9"], ["7.1"], ["59,"], ["#18"]]
    found = variable_columns(cols, rows)
    assert found and found[0].rejected == 2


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


def test_significance_letters_and_thousands_are_formatting():
    from ampliconflow.enrich.variables import parse_measurement

    marked = parse_measurement("7.47 ± 0.04c")
    assert (marked.value, marked.uncertainty) == (7.47, 0.04)
    thousands = parse_measurement("21,552 ± 2540")
    assert thousands.value == 21552.0


def test_a_real_chemistry_table_yields_its_variables():
    from ampliconflow.enrich.variables import variable_columns

    columns = ["Soil", "pH", "EC (dS·m−1)", "Organic C (%)", "Total N (%)", "CEC (cmol( +) kg−1)"]
    rows = [["Control", "7.47 ± 0.04c", "2.41 ± 0.01f", "3.97 ± 0.05f", "0.08 ± 0.00f", "13.1 ± 1.27f"],
            ["MSWC 10%", "7.31 ± 0.10d", "3.92 ± 0.02c", "6.93 ± 0.17e", "0.43 ± 0.00c", "22.5 ± 0.69c"],
            ["BC 10%", "7.22 ± 0.05d", "2.50 ± 0.04e", "13.8 ± 0.51c", "0.15 ± 0.00c", "14.8 ± 0.21ef"]]
    found = {v.variable for v in variable_columns(columns, rows) if v.known}
    assert found == {"pH", "electrical conductivity", "organic carbon",
                     "total nitrogen", "cec"}


def test_every_numeric_column_parses_even_when_unfamiliar():
    from ampliconflow.enrich.variables import variable_columns

    columns = ["Soil", "DOC (g kg−1)", "As tot (mg kg−1)", "Sb tot (mg kg−1)"]
    rows = [["Control", "0.02 ± 0.00 e", "175 ± 20", "21,552 ± 2540"],
            ["MSWC 10%", "0.38 ± 0.00c", "167 ± 14", "21,324 ± 2700"],
            ["BC 10%", "0.02 ± 0.00e", "114 ± 6", "19,967 ± 3100"]]
    found = {v.variable: v for v in variable_columns(columns, rows)}
    assert "dissolved organic carbon" in found
    assert "element As (tot)" in found and "element Sb (tot)" in found
    assert found["element Sb (tot)"].measurements[0].value == 21552.0
    soil = [v for v in variable_columns(columns, rows) if v.variable == "soil"]
    assert soil and soil[0].kind == "label"


def test_chemical_names_come_from_the_ontology():
    from ampliconflow.enrich.variables import chem

    nitrate = chem("NO3-N (mg kg−1)")
    assert nitrate and nitrate["chebi_id"] == "CHEBI:17632"
    assert nitrate["formula"] == "NO3"


def test_a_method_in_the_header_is_kept_and_the_analyte_resolved():
    from ampliconflow.enrich.variables import variable_columns

    rows = [["1.2"], ["2.4"], ["3.1"]]
    found = variable_columns(["DTPA Cu (mg kg−1)"], rows)[0]
    assert found.variable == "element Cu"
    assert found.method == "DTPA" and found.method_class == "extractable"
