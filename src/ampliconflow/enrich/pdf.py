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
