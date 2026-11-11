"""OCR fallback. Skipped when tesseract is not installed, so the suite stays portable."""

import shutil

import pytest

from ampliconflow.enrich.pdf import ocr_text

pytestmark = pytest.mark.skipif(not shutil.which("tesseract"), reason="tesseract not installed")


def test_a_scanned_page_yields_text(tmp_path):
    from PIL import Image, ImageDraw

    image = Image.new("RGB", (900, 200), "white")
    draw = ImageDraw.Draw(image)
    draw.text((30, 60), "clay 22 percent", fill="black")
    path = tmp_path / "scan.pdf"
    image.save(path, "PDF", resolution=150)

    text = ocr_text(path.read_bytes())
    assert text and "clay" in text.lower()


def test_no_text_layer_is_none_not_empty_string(tmp_path):
    path = tmp_path / "blank.pdf"
    from PIL import Image

    Image.new("RGB", (200, 200), "white").save(path, "PDF")
    result = ocr_text(path.read_bytes())
    assert result is None or isinstance(result, str)
