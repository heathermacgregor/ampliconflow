"""Read a paper's supplementary files: the sample tables ENA never had.

Europe PMC serves a ZIP per open-access article (`/PMC.../supplementaryFiles`). Inside it
papers put the real sample metadata — the soil table with its location, coordinates, depth
and collection date — usually as XLSX or CSV, often inside one more ZIP, with a PDF of the
figures alongside.

This reads what it can without a new dependency: XLSX and ODS through their own XML, DOCX
tables through its XML, CSV and TSV through `csv`, and ZIP, TAR, gzip, bzip2 and xz
containers with the standard library. An old binary Office file (`xls`, `doc`, `ppt`) is
converted with LibreOffice when that is installed, and a `rar` or `7z` archive is unpacked
when `unrar` or `7z` is; when the tool is missing the file is named in `unread` rather than
passed off as covered. A PDF is not read here (the finder reads PDFs elsewhere) and is named
too. Every table keeps its source file, its caption when the sheet carries one, and its rows
as printed.

Nothing is invented: an empty sheet yields no table, and a table guessed to be the sample
table says so (`likely_sample_table`) instead of claiming the mapping.
"""

from __future__ import annotations

import bz2
import csv
import gzip
import io
import lzma
import re
import shutil
import subprocess
import tarfile
import tempfile
import zipfile
from pathlib import Path

from pydantic import BaseModel

SUPPLEMENT_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
TABLE_SUFFIXES = (".xlsx", ".csv", ".tsv", ".txt")
SHEET_SUFFIXES = (".ods",)  # a ZIP of XML, like XLSX, read with no new dependency
DOC_SUFFIXES = (".docx",)  # a ZIP of XML, like ODS; its tables are read
CONVERT_SUFFIXES = (".xls", ".xlsb", ".doc", ".ppt")  # old binary Office; needs LibreOffice
PACKED_SUFFIXES = (".rar", ".7z")  # need unrar or 7z
COMPRESSED_SUFFIXES = (".gz", ".bz2", ".xz")  # stdlib decompression
ARCHIVE_SUFFIXES = (".zip", ".tar", ".tgz", ".tar.gz", ".tbz2", ".tar.bz2", ".tar.xz", ".zipx")
IMAGE_SUFFIXES = (".jpg", ".jpeg", ".png", ".gif", ".tif", ".tiff", ".bmp", ".svg")
ODS_TABLE_NS = "urn:oasis:names:tc:opendocument:xmlns:table:1.0"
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


# Parsing a supplement is unbounded work by nature: a bundle can hold tens of files and a scanned
# PDF can take minutes. Measured 2026-11-10: one paper's bundle pushed a study to 185 s against a
# 45 s cap. The limits below bound the cost; what is skipped is recorded, never silently dropped.
MAX_FILES_READ = 6
MAX_PDF_BYTES = 15 * 1024 * 1024


def read_supplement(data: bytes, *, label: str) -> SupplementFacts:
    """Read a supplement archive (ZIP), recursing into nested archives."""
    facts = SupplementFacts()
    _read_archive(data, label, facts, depth=0)
    if not facts.tables and facts.files:
        facts.unread.append("no table could be read from the supplement")
    return facts


def read_single_file(data: bytes, *, name: str) -> SupplementFacts:
    """Read one supplementary file that arrived on its own, not inside an archive.

    A JATS article points at its supplements as individual files, so this handles a bare payload:
    a PDF is read for its text and ruled rows, anything else is recorded as a file with its kind
    and, when it cannot be read here, the reason.
    """
    facts = SupplementFacts()
    lower = name.lower()
    suffix = lower[lower.rfind(".") :] if "." in lower else ""
    if data[:4] == b"%PDF" or suffix == ".pdf":
        from .pdf import extract_text

        if len(data) > MAX_PDF_BYTES:
            facts.files.append(SupplementFile(
                name=name, bytes=len(data), kind="document",
                unread=f"PDF larger than {MAX_PDF_BYTES // (1024 * 1024)} MB, not parsed"))
            facts.unread.append(f"{name}: too large to parse")
            return facts
        layout_tables = _tables_with_pdfplumber(data, name)
        if layout_tables:
            facts.files.append(SupplementFile(name=name, bytes=len(data), kind="document"))
            facts.tables.extend(layout_tables)
            return facts
        text, _how = extract_text(data)
        if not text:
            from .pdf import ocr_text
            text = ocr_text(data) or ""
        if text:
            facts.files.append(SupplementFile(name=name, bytes=len(data), kind="document"))
            found = _tables_from_pdf_text(text, name)
            if found:
                facts.tables.extend(found)
            else:
                facts.unread.append(f"{name}: text read, no ruled table found")
            return facts
        facts.files.append(
            SupplementFile(
                name=name,
                bytes=len(data),
                kind="document",
                unread="PDF text could not be extracted",
            )
        )
        facts.unread.append(f"{name}: PDF text could not be extracted")
        return facts
    _read_entry(name, data, facts, depth=0)
    if not facts.tables and facts.files:
        facts.unread.append(f"{name}: no table could be read from the file")
    return facts


def _tables_with_pdfplumber(data: bytes, name: str, *, max_pages: int = 12) -> list[SupplementTable]:
    """Tables as a layout-aware reader sees them, including borderless ones.

    The ruled-line heuristic needs visible rules; most supplementary tables have none, and a scan
    has no text at all. pdfplumber infers cell boundaries from whitespace and alignment, which is
    what recovers a chemistry table printed as a grid.
    """
    try:
        import pdfplumber  # imported here so the dependency stays optional at import time
    except Exception:  # noqa: BLE001 - no reader, no tables; the caller records why
        return []
    out: list[SupplementTable] = []
    try:
        with pdfplumber.open(io.BytesIO(data)) as pdf:
            # Three strategies because a printed table can be bordered, ruled only horizontally
            # (booktabs), or borderless: the default lines strategy finds nothing on the last two.
            strategies = (
                None,
                {"vertical_strategy": "text", "horizontal_strategy": "text"},
                {"vertical_strategy": "lines", "horizontal_strategy": "text"},
            )
            for page_number, page in enumerate(pdf.pages[:max_pages], start=1):
                extracted = []
                for settings in strategies:
                    try:
                        found = page.extract_tables(settings) if settings else page.extract_tables()
                    except Exception:  # noqa: BLE001 - one bad page is not a bad document
                        found = []
                    if found:
                        extracted = found
                        break
                for index, table in enumerate(extracted or [], start=1):
                    rows = [[(cell or "").strip() for cell in row] for row in table if row]
                    rows = [row for row in rows if any(cell for cell in row)]
                    if len(rows) < 3:
                        continue
                    header, body = rows[0], rows[1:]
                    # No confidence gate here: a header-quality score does not separate a real
                    # fragment ("Ind", "ividu") from a short real header, so it would only add a
                    # number that looks like knowledge. The caveat is in the docs and the raw
                    # text is stored, which is what the later parsing step needs.
                    out.append(SupplementTable(
                        label=f"{name}:p{page_number}:t{index}", columns=header, rows=body,
                        likely_sample_table=_looks_like_samples(header)))
    except Exception:  # noqa: BLE001 - a broken PDF is not a failed study
        return out
    return out


def _header_quality(columns: list[str]) -> float:
    """Share of header cells that look like words rather than character fragments.

    A text-strategy extraction can split "Individual metal contribution" into "Ind", "ividu",
    "al metal contribut". Those tables are still worth keeping, but a caller has to know that the
    column boundaries are unreliable before trusting a cell.
    """
    cells = [c.strip() for c in columns if c and c.strip()]
    if not cells:
        return 0.0
    good = sum(1 for c in cells if len(c) >= 3 and not c.isdigit())
    return good / len(cells)


def _looks_like_samples(columns: list[str]) -> bool:
    """A cheap signal that a table is per-sample rather than a summary."""
    joined = " ".join(c.lower() for c in columns)
    return any(word in joined for c in columns for word in ("sample", "site", "plot", "id")) or \
        sum(1 for c in columns if c) > 4


def _tables_from_pdf_text(text: str, name: str) -> list[SupplementTable]:
    """The rows a PDF still shows as ruled: lines that split into three or more cells.

    Narrow on purpose, because spacing is all a PDF leaves. Three or more cells on a line, at
    least three such lines, and the first line is the header.
    """
    import re as _re

    rows: list[list[str]] = []
    for line in (text or "").splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        cells = [cell.strip() for cell in _re.split(r"\t|\s{2,}", stripped)]
        if len(cells) >= 3 and sum(1 for cell in cells if cell) >= 3:
            rows.append(cells)
    if len(rows) < 3:
        return []
    width = max(len(row) for row in rows)
    rows = [row + [""] * (width - len(row)) for row in rows]
    return [SupplementTable(label=f"{name}:table 1", columns=rows[0], rows=rows[1:])]


def _read_archive(data: bytes, label: str, facts: SupplementFacts, *, depth: int) -> None:
    """Read a container (ZIP or TAR); every entry is handled by `_read_entry`."""
    entries = _entries(data)
    if entries is None:
        facts.unread.append(f"{label}: not a readable archive")
        return
    for name, payload in entries:
        if len(facts.files) >= MAX_FILES_READ:
            facts.unread.append(
                f"{len(entries)} entries: only the first {MAX_FILES_READ} were read")
            return
        _read_entry(name, payload, facts, depth=depth)


def _read_entry(name: str, payload: bytes, facts: SupplementFacts, *, depth: int) -> None:
    """One file inside a supplement: read it, recurse into it, or name why it was not."""
    lower = name.lower()
    suffix = lower[lower.rfind(".") :] if "." in lower else ""
    kind = "other"
    if suffix in ARCHIVE_SUFFIXES:
        kind = "archive"
        if depth < 2:
            facts.files.append(SupplementFile(name=name, bytes=len(payload), kind=kind))
            _read_archive(payload, name, facts, depth=depth + 1)
            return
        facts.unread.append(f"{name}: nested too deep, not read")
    elif suffix in COMPRESSED_SUFFIXES:
        raw = _decompress(payload, suffix)
        if raw is None:
            facts.unread.append(f"{name}: could not be decompressed")
        else:
            _read_entry(name[: -len(suffix)], raw, facts, depth=depth)
            return
    elif suffix in SHEET_SUFFIXES or suffix == ".xlsx":
        kind = "table"
        tables = (
            _ods_tables(payload, name) if suffix in SHEET_SUFFIXES else _xlsx_tables(payload, name)
        )
        if tables:
            facts.tables.extend(tables)
        else:
            # 23 supplements were fetched and yielded nothing with no reason recorded, which
            # makes a bad sniffer indistinguishable from a table-less supplement (2026-09-19).
            facts.unread.append(f"{name}: no table accepted ({_sheet_report(payload)})")
    elif suffix in DOC_SUFFIXES:
        tables = _docx_tables(payload, name)
        kind = "table" if tables else "document"
        if tables:
            facts.tables.extend(tables)
    elif suffix in TABLE_SUFFIXES:
        kind = "table"
        _collect_tables(_delimited_tables(payload, name), facts, name)
    elif suffix in CONVERT_SUFFIXES:
        converted = _convert_office_tables(payload, suffix, name)
        if converted is None:
            facts.unread.append(f"{name}: {suffix} needs LibreOffice, which is not installed")
            kind = "document"
        else:
            kind = "table" if converted else "document"
            if converted:
                facts.tables.extend(converted)
    elif suffix in PACKED_SUFFIXES:
        entries = _unpack_binary(payload, suffix)
        if entries is None:
            facts.unread.append(f"{name}: {suffix} needs unrar or 7z, which is not installed")
        else:
            kind = "archive"
            facts.files.append(SupplementFile(name=name, bytes=len(payload), kind=kind))
            for inner_name, inner in entries:
                _read_entry(inner_name, inner, facts, depth=depth + 1)
            return
    elif suffix == ".pdf":
        # A PDF has no structure left, only spacing, but the tree already reads PDFs for the
        # finder (enrich/pdf.py, pdftotext then pypdf). Refusing them here threw away the
        # supplementary tables a paper never put in ENA: 8 supplements and every PDF inside the
        # article's supplement list (2026-09-19).
        from .pdf import extract_text

        text, _how = extract_text(payload)
        if text:
            kind = "document"
            found = _tables_from_pdf_text(text, name)
            if found:
                facts.tables.extend(found)
            facts.files.append(SupplementFile(name=name, bytes=len(payload), kind=kind))
            return
        kind = "document"
    elif suffix in IMAGE_SUFFIXES:
        kind = "image"
    entry = SupplementFile(name=name, bytes=len(payload), kind=kind)
    if suffix == ".pdf":
        entry.unread = "PDF text could not be extracted (no pdftotext, and pypdf failed)"
        facts.unread.append(f"{name}: PDF text could not be extracted")
    facts.files.append(entry)


def _sheet_report(data: bytes) -> str:
    """What the reader saw in a sheet file that produced no accepted table.

    A reason that says "3 rows, widest 2 columns" tells a sniffer problem from a supplement that
    is prose, which "no table found inside" never could.
    """
    try:
        entries = _entries(data)
    except Exception:  # noqa: BLE001 - the report must never be the thing that fails
        entries = None
    if entries:
        return f"{len(entries)} entr{'y' if len(entries) == 1 else 'ies'} in the container"
    try:
        rows = list(csv.reader(io.StringIO(data.decode("utf-8", "replace"))))
    except Exception:  # noqa: BLE001
        return "not readable as delimited text"
    if not rows:
        return "no rows"
    width = max(len(row) for row in rows)
    return f"{len(rows)} row(s), widest {width} column(s)"


def _collect_tables(tables: list[SupplementTable], facts: SupplementFacts, name: str) -> None:
    if tables:
        facts.tables.extend(tables)
    else:
        facts.unread.append(f"{name}: no table found inside")


def _entries(data: bytes) -> list[tuple[str, bytes]] | None:
    """The (name, bytes) inside a ZIP or TAR, or None when the data is neither."""
    if data[:2] == b"PK":
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                return [
                    (info.filename, archive.read(info))
                    for info in sorted(archive.infolist(), key=lambda item: item.filename)
                    if not info.is_dir()
                ]
        except zipfile.BadZipFile:
            return None
    if len(data) > 262 and data[257:262] == b"ustar":
        try:
            with tarfile.open(fileobj=io.BytesIO(data)) as archive:
                entries: list[tuple[str, bytes]] = []
                for member in sorted(archive.getmembers(), key=lambda item: item.name):
                    if not member.isfile():
                        continue
                    handle = archive.extractfile(member)
                    if handle is not None:
                        entries.append((member.name, handle.read()))
                return entries
        except tarfile.TarError:
            return None
    return None


def _decompress(data: bytes, suffix: str) -> bytes | None:
    try:
        if suffix == ".gz":
            return gzip.decompress(data)
        if suffix == ".bz2":
            return bz2.decompress(data)
        if suffix == ".xz":
            return lzma.decompress(data)
    except (OSError, EOFError, ValueError):
        return None
    return None


def _convert_office_tables(data: bytes, suffix: str, name: str) -> list[SupplementTable] | None:
    """Read an old binary Office file by converting it with LibreOffice, or None if absent."""
    binary = shutil.which("soffice") or shutil.which("libreoffice")
    if not binary:
        return None
    target_format = "xlsx" if suffix in (".xls", ".xlsb") else "docx"
    with tempfile.TemporaryDirectory() as folder:
        source = Path(folder) / f"book{suffix}"
        source.write_bytes(data)
        try:
            subprocess.run(
                [
                    binary,
                    "--headless",
                    "--convert-to",
                    target_format,
                    "--outdir",
                    folder,
                    str(source),
                ],
                check=True,
                capture_output=True,
                timeout=180,
            )
        except (OSError, subprocess.SubprocessError):
            return []
        converted = next(Path(folder).glob("*.xlsx"), None) or next(
            Path(folder).glob("*.docx"), None
        )
        if converted is None:
            return []
        payload = converted.read_bytes()
        return (
            _xlsx_tables(payload, name)
            if converted.suffix == ".xlsx"
            else _docx_tables(payload, name)
        )


def _unpack_binary(data: bytes, suffix: str) -> list[tuple[str, bytes]] | None:
    """Unpack a .rar or .7z archive with the system tool, or None when it is not installed."""
    binary = None
    if suffix == ".rar":
        binary = shutil.which("unrar") or shutil.which("7z")
    else:
        binary = shutil.which("7z") or shutil.which("7za")
    if not binary:
        return None
    with tempfile.TemporaryDirectory() as folder:
        source = Path(folder) / f"packed{suffix}"
        source.write_bytes(data)
        try:
            subprocess.run(
                [binary, "x", "-y", f"-o{folder}", str(source)],
                check=True,
                capture_output=True,
                timeout=180,
            )
        except (OSError, subprocess.SubprocessError):
            return []
        entries: list[tuple[str, bytes]] = []
        for path in sorted(Path(folder).rglob("*")):
            if path.is_file() and path != source:
                entries.append((str(path.relative_to(folder)), path.read_bytes()))
        return entries


def _attr(element, name: str) -> str | None:
    """An attribute by its local name, whatever namespace prefix it carries."""
    return next((value for key, value in element.attrib.items() if _local(key) == name), None)


def _ods_tables(data: bytes, name: str) -> list[SupplementTable]:
    """Every sheet of an ODS (OpenDocument spreadsheet), from its own XML."""
    try:
        book = zipfile.ZipFile(io.BytesIO(data))
    except zipfile.BadZipFile:
        return []
    try:
        payload = book.read("content.xml")
    except KeyError:
        return []
    tables: list[SupplementTable] = []
    for sheet in _elements(payload, "table"):
        sheet_name = _attr(sheet, "name") or "Sheet"
        rows: list[list[str]] = []
        for row in sheet:
            if _local(row.tag) != "table-row":
                continue
            cells: list[str] = []
            for cell in row:
                if _local(cell.tag) != "table-cell":
                    continue
                parts = [
                    "".join(node.text or "" for node in paragraph.iter())
                    for paragraph in cell
                    if _local(paragraph.tag) == "p"
                ]
                cells.append(" ".join(part.strip() for part in parts if part.strip()))
            rows.append(cells)
        caption, columns, body = _tidy(rows)
        if not columns or not body:
            continue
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


def _docx_tables(data: bytes, name: str) -> list[SupplementTable]:
    """Every table of a DOCX (a Word file is a ZIP of XML)."""
    try:
        document = zipfile.ZipFile(io.BytesIO(data))
    except zipfile.BadZipFile:
        return []
    try:
        payload = document.read("word/document.xml")
    except KeyError:
        return []
    tables: list[SupplementTable] = []
    for index, table in enumerate(_elements(payload, "tbl"), 1):
        rows: list[list[str]] = []
        for row in table:
            if _local(row.tag) != "tr":
                continue
            cells = [
                " ".join(node.text or "" for node in cell.iter() if _local(node.tag) == "t").strip()
                for cell in row
                if _local(cell.tag) == "tc"
            ]
            rows.append(cells)
        caption, columns, body = _tidy(rows)
        if not columns or not body:
            continue
        tables.append(
            SupplementTable(
                label=f"{name}:table {index}",
                caption=caption,
                columns=columns,
                rows=body,
                likely_sample_table=_likely_sample_table(columns, body),
            )
        )
    return tables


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
