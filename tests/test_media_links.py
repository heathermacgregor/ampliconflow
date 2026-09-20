"""A media element anywhere in the JATS is a supplement pointer."""

from __future__ import annotations

from ampliconflow.enrich.protocols import article_facts

JATS = """<article xmlns:xlink="http://www.w3.org/1999/xlink">
  <body><sec><p>Sampling followed the protocol.</p></sec></body>
  <supplementary-material id="SM1">
    <p>Click here for additional data file.</p></supplementary-material>
  <media xlink:href="Data_Sheet_1.DOCX" mimetype="application"/>
  <media xlink:href="https://example.org/extra.xlsx" mimetype="application"/>
</article>"""


def test_media_hrefs_are_captured_even_outside_the_supplementary_element():
    facts = article_facts(JATS)
    assert "Data_Sheet_1.DOCX" in facts.supplement_links
    assert "https://example.org/extra.xlsx" in facts.supplement_links


def test_the_supplement_text_is_still_recorded():
    facts = article_facts(JATS)
    assert any("Click here" in text for text in facts.supplements)
