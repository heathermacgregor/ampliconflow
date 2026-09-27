"""The assembled HTML report."""

from __future__ import annotations

from ampliconflow.downstream.report import write_html_report


def report() -> dict:
    return {
        "study": "PRJX",
        "samples": 31,
        "features": 22114,
        "reads": 6854323,
        "shannon_median": 5.18,
        "richness": {"min": 482, "median": 1227, "max": 2606},
        "rarefaction": {"2000": {"median": 415, "samples": 31}},
        "ordination": {"method": "pcoa", "distance": "bray-curtis", "explained": [0.2, 0.11]},
        "composition": {
            "rank": "phylum",
            "top": [{"name": "Pseudomonadota", "share": 0.31, "reads": 100}],
        },
        "statistics": {"permanova p": 0.01},
        "phylogenetic": {"available": False, "reason": "no Newick tree beside the table"},
    }


def test_report_contains_the_numbers_it_was_given(tmp_path) -> None:
    path = write_html_report(report(), tmp_path)
    text = path.read_text()
    assert path.name == "report.html"
    assert "PRJX" in text
    assert "22,114" in text or "22114" in text
    assert "Rarefaction" in text and "415" in text
    assert "Pseudomonadota" in text
    assert "permanova p" in text
    assert "no Newick tree" in text
    assert text.startswith("<!doctype html>")


def test_report_names_the_files_it_wrote(tmp_path) -> None:
    from ampliconflow.downstream.figures import stacked_bar_svg, write_figures

    written = write_figures(tmp_path, {"stacked": stacked_bar_svg({"a": {"x": 1}})})
    path = write_html_report(report(), tmp_path, files=written)
    assert "Files written" in path.read_text()
    assert "stacked.svg" in path.read_text()


def test_report_handles_a_minimal_payload(tmp_path) -> None:
    path = write_html_report({"study": "bare"}, tmp_path)
    text = path.read_text()
    assert "bare" in text
    assert "Overview" not in text or "bare" in text
    assert "Phylogenetic diversity" in text
