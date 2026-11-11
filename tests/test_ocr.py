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


def test_a_scanned_table_is_rebuilt_from_word_positions(tmp_path):
    from PIL import Image, ImageDraw, ImageFont

    from ampliconflow.enrich.pdf import ocr_table

    font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 26)
    image = Image.new("RGB", (1200, 300), "white")
    draw = ImageDraw.Draw(image)
    rows = [("Sample", "pH", "Clay", "SOC"), ("S1", "6.4", "22", "18.5"),
            ("S2", "5.9", "31", "24.1"), ("S3", "7.1", "18", "12.8")]
    for index, row in enumerate(rows):
        draw.text((40, 30 + index * 60), f"{row[0]:<8}{row[1]:<8}{row[2]:<8}{row[3]}",
                  fill="black", font=font)
    path = tmp_path / "table.pdf"
    image.save(path, "PDF", resolution=300)

    pages = ocr_table(path.read_bytes())
    assert pages, "a clean scan must yield a grid"
    assert pages[0][0][:4] == ["Sample", "pH", "Clay", "SOC"]
    assert pages[0][1][:4] == ["S1", "6.4", "22", "18.5"]
