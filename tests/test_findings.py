from ampliconflow.enrich.findings import findings

TEXT = ("Cadmium rose with pH (rho = 0.61, p < 0.001, n = 1760). "
        "The model explained 42% of variance (R2 = 0.42). No association was found.")


def test_extracts_statistic_sentences_only():
    rows = findings(TEXT)
    assert len(rows) == 2
    assert rows[0]["rho"] == "0.61" and rows[0]["n"] == "1760"
    assert rows[1]["r2"] == "0.42"


def test_keeps_the_sentence_for_checking():
    rows = findings(TEXT)
    assert "Cadmium rose with pH" in rows[0]["sentence"]


def test_ignores_prose_with_no_number():
    assert findings("We sampled soils across France and measured metals.") == []
