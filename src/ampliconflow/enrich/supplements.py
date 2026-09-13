"""Read a paper's supplementary files: the sample tables ENA never had.

Europe PMC serves a ZIP per open-access article (`/PMC.../supplementaryFiles`). Inside it
papers put the real sample metadata — the soil table with its location, coordinates, depth
and collection date — usually as XLSX or CSV, often inside one more ZIP, with a PDF of the
figures alongside.

This reads what it can without a new dependency: XLSX through the format's own XML, CSV and
TSV through `csv`, nested archives recursively. A PDF is not read (no text extractor here)
and is named in `unread` rather than passed off as covered. Every table keeps its source
file, its caption when the sheet carries one, and its rows as printed.

Nothing is invented: an empty sheet yields no table, and a table guessed to be the sample
table says so (`likely_sample_table`) instead of claiming the mapping.
"""

from __future__ import annotations

import csv
import io
import re
import zipfile

from pydantic import BaseModel

SUPPLEMENT_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
TABLE_SUFFIXES = (".xlsx", ".csv", ".tsv", ".txt")
IMAGE_SUFFIXES = (".jpg", ".jpeg", ".png", ".gif", ".tif", ".tiff")
SAMPLE_ID = re.compile(r"^(?:SAM[A-Z]?\d+|[ED]R[RS]\d+|PRJ[A-Z]{2}\d+)$", re.IGNORECASE)
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


class SupplementFile(BaseModel):
    """One file inside a supplement, and whether it was read."""

    name: str
    bytes: int
    kind: str  # table | document | image | archive | other
    unread: str | None = None


class SupplementTable(BaseModel):
    """A table from a supplement, as printed, with the file and sheet it came from."""

    label: str
    caption: str | None = None
    columns: list[str] = []
    rows: list[list[str]] = []
    likely_sample_table: bool = False


class SupplementFacts(BaseModel):
    """What a supplement held, what was read, and what was not."""

    files: list[SupplementFile] = []
    tables: list[SupplementTable] = []
    unread: list[str] = []


def read_supplement(data: bytes, *, label: str) -> SupplementFacts:
    """Read a supplement archive (ZIP), recursing into nested archives."""
    facts = SupplementFacts()
    _read_archive(data, label, facts, depth=0)
    if not facts.tables and facts.files:
        facts.unread.append("no table could be read from the supplement")
    return facts


def _read_archive(data: bytes, label: str, facts: SupplementFacts, *, depth: int) -> None:
    try:
        archive = zipfile.ZipFile(io.BytesIO(data))
    except zipfile.BadZipFile:
        facts.unread.append(f"{label}: not a readable archive")
        return
    for info in sorted(archive.infolist(), key=lambda item: item.filename):
        if info.is_dir():
            continue
        name = info.filename
        suffix = name[name.rfind(".") :].lower() if "." in name else ""
        payload = archive.read(info)
        kind = "other"
        if suffix == ".zip":
            kind = "archive"
            if depth < 2:
                facts.files.append(SupplementFile(name=name, bytes=info.file_size, kind=kind))
                _read_archive(payload, name, facts, depth=depth + 1)
                continue
            facts.unread.append(f"{name}: nested too deep, not read")
        elif suffix in TABLE_SUFFIXES:
            kind = "table"
            tables = (
                _xlsx_tables(payload, name)
                if suffix == ".xlsx"
                else _delimited_tables(payload, name)
            )
            if tables:
                facts.tables.extend(tables)
            else:
                facts.unread.append(f"{name}: no table found inside")
        elif suffix == ".pdf":
            kind = "document"
        elif suffix in IMAGE_SUFFIXES:
            kind = "image"
        entry = SupplementFile(name=name, bytes=info.file_size, kind=kind)
        if kind == "document":
            entry.unread = "PDF text is not read here (no extractor)"
            facts.unread.append(f"{name}: PDF not read")
        facts.files.append(entry)


# -- table readers ---------------------------------------------------------------


def _tidy(rows: list[list[str]]) -> tuple[str | None, list[str], list[list[str]]]:
    """Split leading caption rows from the header and the data, and trim ragged rows."""
    rows = [[cell.strip() for cell in row] for row in rows]
    rows = [row for row in rows if any(cell for cell in row)]
    if not rows:
        return None, [], []
    header_at = next(
        (index for index, row in enumerate(rows) if sum(1 for cell in row if cell) >= 2), 0
    )
    caption_rows = rows[:header_at]
    caption = " ".join(cell for row in caption_rows for cell in row if cell).strip() or None
    columns = rows[header_at]
    width = len(columns)
    body = [(row + [""] * width)[:width] for row in rows[header_at + 1 :]]
    return caption, columns, body


def _likely_sample_table(columns: list[str], rows: list[list[str]]) -> bool:
    """Whether this looks like the sample table: coordinates, or sample accessions."""
    names = " ".join(column.lower() for column in columns)
    if ("lat" in names and "lon" in names) or "sample" in names:
        return True
    return any(
        SAMPLE_ID.match(cell) for row in rows[:20] for cell in row if cell and len(cell) < 24
    )


def _delimited_tables(data: bytes, name: str) -> list[SupplementTable]:
    text = data.decode("utf-8", "replace")
    sample = text[:4096]
    delimiter = "\t" if sample.count("\t") > sample.count(",") else ","
    rows = [row for row in csv.reader(io.StringIO(text), delimiter=delimiter)]
    caption, columns, body = _tidy(rows)
    if not columns or not body:
        return []
    return [
        SupplementTable(
            label=name,
            caption=caption,
            columns=columns,
            rows=body,
            likely_sample_table=_likely_sample_table(columns, body),
        )
    ]


def _xlsx_tables(data: bytes, name: str) -> list[SupplementTable]:
    """Every sheet of an XLSX, read from the format's own XML."""
    try:
        book = zipfile.ZipFile(io.BytesIO(data))
    except zipfile.BadZipFile:
        return []
    shared: list[str] = []
    if "xl/sharedStrings.xml" in book.namelist():
        for item in _elements(book.read("xl/sharedStrings.xml"), "si"):
            shared.append(
                "".join(node.text or "" for node in item.iter() if _local(node.tag) == "t")
            )
    names = [
        element.get("name") or "" for element in _elements(book.read("xl/workbook.xml"), "sheet")
    ]
    sheets = sorted(
        entry for entry in book.namelist() if re.fullmatch(r"xl/worksheets/sheet\d+\.xml", entry)
    )
    tables: list[SupplementTable] = []
    for index, sheet in enumerate(sheets):
        rows = _sheet_rows(book.read(sheet), shared)
        caption, columns, body = _tidy(rows)
        if not columns or not body:
            continue
        sheet_name = (
            names[index] if index < len(names) and names[index] else sheet.rsplit("/", 1)[-1]
        )
        tables.append(
            SupplementTable(
                label=f"{name}:{sheet_name}",
                caption=caption,
                columns=columns,
                rows=body,
                likely_sample_table=_likely_sample_table(columns, body),
            )
        )
    return tables


def _sheet_rows(payload: bytes, shared: list[str]) -> list[list[str]]:
    rows: list[list[str]] = []
    for row in _elements(payload, "row"):
        cells: dict[int, str] = {}
        for cell in row:
            if _local(cell.tag) != "c":
                continue
            reference = cell.get("r") or ""
            letters = re.sub(r"\d", "", reference)
            column = 0
            for character in letters:
                column = column * 26 + (ord(character.upper()) - 64)
            kind = cell.get("t")
            value = next((node for node in cell if _local(node.tag) == "v"), None)
            if kind == "s" and value is not None and (value.text or "").isdigit():
                text = shared[int(value.text)]
            elif kind == "inlineStr":
                text = "".join(node.text or "" for node in cell.iter() if _local(node.tag) == "t")
            else:
                text = (value.text if value is not None else "") or ""
            cells[column or 1] = text
        rows.append([cells.get(index, "") for index in range(1, max(cells) + 1)] if cells else [])
    return rows


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1].lower()


def _elements(payload: bytes, name: str):
    import xml.etree.ElementTree as ET

    try:
        root = ET.fromstring(payload)
    except ET.ParseError:
        return []
    return [element for element in root.iter() if _local(element.tag) == name]
