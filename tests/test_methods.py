from ampliconflow.enrich.methods import methods_from_text

TEXT = """Title line
Materials and Methods
DNA was extracted with the DNeasy kit. Primers 515F and 806R were used.
Sequencing was performed on a MiSeq.
Results
We found things.
"""


def test_methods_are_bounded_by_headings():
    text = methods_from_text(TEXT)
    assert "DNeasy" in text and "MiSeq" in text
    assert "We found things" not in text


def test_no_methods_heading_is_an_empty_string():
    assert methods_from_text("Introduction\nSome prose.\nResults\nMore prose.") == ""


def test_numbered_heading_is_recognised():
    text = methods_from_text("1. Methods\nSoil was sieved.\n2. Results\nNothing.")
    assert "sieved" in text
