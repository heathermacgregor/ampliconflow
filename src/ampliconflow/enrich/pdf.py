"""Read a paper's PDF when its publisher offers one and Europe PMC has no XML.

Many papers are not open access in Europe PMC, so there is no JATS full text, but the DOI
often still resolves to a readable PDF. `extract_text` tries the system `pdftotext` first
(best layout handling, needs poppler) and falls back to `pypdf` (pure Python, so it works on
a node without poppler). When neither is present the caller is told so, rather than handed an
empty string that looks like an article with no methods.
"""

from __future__ import annotations

import io
import shutil
import subprocess
import tempfile
from pathlib import Path


def reader_available() -> bool:
    """True when some PDF reader is installed, so a failure can be named honestly.

    Without this, an environment missing both `pdftotext` and `pypdf` reports every PDF as "no
    extractable text", which blames the document for a missing dependency (2026-11-10).
    """
    if shutil.which("pdftotext"):
        return True
    try:
        import pypdf  # noqa: F401
    except Exception:  # noqa: BLE001 - any import failure means no reader
        return False
    return True


def extract_text(data: bytes) -> tuple[str | None, str]:
    """Text from PDF bytes and the tool that read it, or (None, "") when nothing could."""
    text = _with_pdftotext(data)
    if text is not None:
        return text, "pdftotext"
    text = _with_pypdf(data)
    if text is not None:
        return text, "pypdf"
    return None, ""


def _with_pdftotext(data: bytes) -> str | None:
    """Read with the system `pdftotext`, or None when it is not installed."""
    binary = shutil.which("pdftotext")
    if not binary:
        return None
    with tempfile.TemporaryDirectory() as folder:
        source = Path(folder) / "paper.pdf"
        target = Path(folder) / "paper.txt"
        source.write_bytes(data)
        try:
            subprocess.run(
                [binary, "-layout", "-enc", "UTF-8", str(source), str(target)],
                check=True,
                capture_output=True,
                timeout=120,
            )
        except (OSError, subprocess.SubprocessError):
            return None
        return target.read_text(errors="replace") if target.exists() else None


def _with_pypdf(data: bytes) -> str | None:
    """Read with `pypdf` when it is installed, or None. Pure Python, no system package."""
    try:
        import pypdf  # type: ignore[import-not-found]
    except ImportError:
        return None
    try:
        reader = pypdf.PdfReader(io.BytesIO(data))
        pages = [page.extract_text() or "" for page in reader.pages]
    except Exception:  # noqa: BLE001 - a broken or encrypted PDF is not a crash
        return None
    return "\n".join(pages)


def ocr_text(data: bytes, *, max_pages: int = 8, dpi: int = 200) -> str | None:
    """Text from a scanned PDF through OCR, or None when OCR is not installed.

    Requires the `tesseract` binary and `pytesseract`. Neither ships with Python, so a missing
    binary returns None and the caller records "no OCR", rather than reporting an empty document.
    """
    if not shutil.which("tesseract"):
        return None
    try:
        import pytesseract
        from PIL import Image
        import pdfplumber
    except Exception:  # noqa: BLE001 - any missing piece means no OCR
        return None
    import io

    chunks: list[str] = []
    try:
        with pdfplumber.open(io.BytesIO(data)) as pdf:
            for page in pdf.pages[:max_pages]:
                image = page.to_image(resolution=dpi).original
                chunks.append(pytesseract.image_to_string(image))
    except Exception:  # noqa: BLE001 - a broken scan is not a failed study
        return None
    text = "\n".join(chunk for chunk in chunks if chunk).strip()
    return text or None


def _merge_complementary_columns(grid: list[list[str]]) -> list[list[str]]:
    """Merge adjacent columns that are never both filled in one row.

    Headers are often centred while values are right-aligned, so the same field lands one column
    apart between the header row and the data rows. Two columns that never share a row are one field.
    """
    changed = True
    while changed and len(grid[0]) > 1:
        changed = False
        for j in range(len(grid[0]) - 1):
            if all(not (row[j] and row[j + 1]) for row in grid):
                for row in grid:
                    row[j] = row[j] or row[j + 1]
                    del row[j + 1]
                changed = True
                break
    return grid


def ocr_table(data: bytes, *, max_pages: int = 4, dpi: int = 300,
              min_rows: int = 3, min_cols: int = 3) -> list[list[list[str]]]:
    """Tables rebuilt from OCR word positions, one list per page.

    Plain OCR collapses a column layout into single spaces, so a text-based table reader finds
    nothing. The word boxes still carry the geometry: words on the same line share a top, and a gap
    wider than a threshold means a new cell. That is enough to rebuild a grid from a scan.
    """
    if not shutil.which("tesseract"):
        return []
    try:
        import pytesseract
        import pdfplumber
        from pytesseract import Output
    except Exception:  # noqa: BLE001 - no OCR, no tables
        return []
    import io

    pages: list[list[list[str]]] = []
    try:
        with pdfplumber.open(io.BytesIO(data)) as pdf:
            for page in pdf.pages[:max_pages]:
                image = page.to_image(resolution=dpi).original
                words = pytesseract.image_to_data(image, output_type=Output.DICT)
                lines: dict[tuple[int, int, int], list[tuple[int, int, str]]] = {}
                for i, text in enumerate(words["text"]):
                    if not str(text).strip():
                        continue
                    key = (words["block_num"][i], words["par_num"][i], words["line_num"][i])
                    lines.setdefault(key, []).append(
                        (int(words["left"][i]), int(words["width"][i]), str(text)))
                # Columns are clusters of word starts across every line, so a value sits under its
                # header even when the spacing differs line to line.
                starts = sorted(left for items in lines.values() for left, _w, _t in items)
                centres: list[float] = []
                for x in starts:
                    if centres and x - centres[-1] <= 25:
                        continue
                    centres.append(float(x))
                if len(centres) < min_cols:
                    continue
                grid: list[list[str]] = []
                for key in sorted(lines):
                    cells: dict[int, list[str]] = {}
                    for left, _w, text in sorted(lines[key]):
                        index = min(range(len(centres)), key=lambda j: abs(centres[j] - left))
                        cells.setdefault(index, []).append(text)
                    row = [" ".join(cells.get(j, [])) for j in range(len(centres))]
                    if sum(1 for c in row if c) >= min_cols:
                        grid.append(row)
                if len(grid) >= min_rows:
                    grid = _merge_complementary_columns(grid)
                    pages.append(grid)
    except Exception:  # noqa: BLE001 - a broken scan is not a failed study
        return pages
    return pages
    return pages
