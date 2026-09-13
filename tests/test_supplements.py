"""Tests for reading a paper's supplementary files, offline."""

import io
import zipfile

from ampliconflow.enrich.supplements import read_supplement

NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"


def _column(index: int) -> str:
    letters = ""
    while index:
        index, remainder = divmod(index - 1, 26)
        letters = chr(65 + remainder) + letters
    return letters


def xlsx_bytes(sheets: dict[str, list[list[str]]]) -> bytes:
    """A minimal XLSX: enough for the reader (shared strings, workbook, sheets)."""
    values: list[str] = []
    for rows in sheets.values():
        for row in rows:
            for cell in row:
                if cell and cell not in values:
                    values.append(cell)
    shared = f'<sst xmlns="{NS}">' + "".join(f"<si><t>{v}</t></si>" for v in values) + "</sst>"
    workbook = (
        f'<workbook xmlns="{NS}"><sheets>'
        + "".join(f'<sheet name="{name}" sheetId="{i + 1}"/>' for i, name in enumerate(sheets))
        + "</sheets></workbook>"
    )
    payload = io.BytesIO()
    with zipfile.ZipFile(payload, "w") as archive:
        archive.writestr("xl/sharedStrings.xml", shared)
        archive.writestr("xl/workbook.xml", workbook)
        for index, rows in enumerate(sheets.values(), 1):
            body = []
            for row_number, row in enumerate(rows, 1):
                cells = "".join(
                    f'<c r="{_column(column)}{row_number}" t="s"><v>{values.index(cell)}</v></c>'
                    for column, cell in enumerate(row, 1)
                    if cell
                )
                body.append(f'<row r="{row_number}">{cells}</row>')
            archive.writestr(
                f"xl/worksheets/sheet{index}.xml",
                f'<worksheet xmlns="{NS}"><sheetData>{"".join(body)}</sheetData></worksheet>',
            )
    return payload.getvalue()


def zip_bytes(files: dict[str, bytes]) -> bytes:
    payload = io.BytesIO()
    with zipfile.ZipFile(payload, "w") as archive:
        for name, data in files.items():
            archive.writestr(name, data)
    return payload.getvalue()


def test_an_xlsx_sheet_is_read_with_its_caption_and_rows():
    sheets = {
        "Supp Table 1": [
            ["Supplemental Table 1. Initial soils."],
            ["Soil Community", "Location", "Latitude", "Longitude", "Depth"],
            ["A", "Valles Caldera", "35.97", "-106.54", "10 cm"],
            ["B", "Valles Caldera", "35.97", "-106.54", "20 cm"],
        ]
    }
    facts = read_supplement(zip_bytes({"tables.xlsx": xlsx_bytes(sheets)}), label="PMC1")

    table = facts.tables[0]
    assert table.label == "tables.xlsx:Supp Table 1"
    assert table.caption == "Supplemental Table 1. Initial soils."
    assert table.columns == ["Soil Community", "Location", "Latitude", "Longitude", "Depth"]
    assert table.rows[0] == ["A", "Valles Caldera", "35.97", "-106.54", "10 cm"]
    assert table.likely_sample_table is True


def test_several_sheets_become_several_tables():
    sheets = {
        "Supp Table 1": [["Community", "Depth"], ["A", "10 cm"]],
        "Supp Table 2": [["Community", "Treatment"], ["A", "water"]],
    }
    facts = read_supplement(zip_bytes({"t.xlsx": xlsx_bytes(sheets)}), label="PMC1")
    assert [table.label for table in facts.tables] == ["t.xlsx:Supp Table 1", "t.xlsx:Supp Table 2"]


def test_a_nested_archive_is_recursed():
    inner = zip_bytes({"samples.csv": b"sample_accession,lat,lon\nSAMEA1,35.97,-106.54\n"})
    facts = read_supplement(zip_bytes({"Supplemental_Files.zip": inner}), label="PMC1")

    assert facts.tables[0].label == "samples.csv"
    assert facts.tables[0].rows == [["SAMEA1", "35.97", "-106.54"]]
    assert facts.tables[0].likely_sample_table is True  # a sample accession in the cells


def test_a_tsv_is_read_with_its_own_delimiter():
    facts = read_supplement(
        zip_bytes({"samples.tsv": b"sample\tlat\tlon\nA\t1.0\t2.0\n"}), label="P"
    )
    assert facts.tables[0].columns == ["sample", "lat", "lon"]


def test_a_pdf_is_named_unread_rather_than_passed_off(capsys=None):
    facts = read_supplement(zip_bytes({"figures.pdf": b"%PDF-1.4 not really"}), label="PMC1")

    assert [item.kind for item in facts.files] == ["document"]
    assert facts.files[0].unread and "PDF" in facts.files[0].unread
    assert facts.tables == []
    assert any("PDF" in note for note in facts.unread)


def test_an_empty_sheet_yields_no_table_and_says_so():
    facts = read_supplement(zip_bytes({"empty.xlsx": xlsx_bytes({"Sheet1": [[], []]})}), label="P")
    assert facts.tables == []
    assert facts.unread


def test_a_broken_archive_is_reported_not_raised():
    facts = read_supplement(b"not a zip at all", label="PMC1")
    assert facts.tables == []
    assert any("not a readable archive" in note for note in facts.unread)
