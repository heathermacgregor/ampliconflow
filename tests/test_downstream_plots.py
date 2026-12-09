"""The house figure style: geometry a reader can rely on, and figures that refuse to lie."""

from __future__ import annotations

import xml.etree.ElementTree as ET

import numpy as np

from ampliconflow.downstream.figstyle import Style, key_layout, wrap
from ampliconflow.downstream.plots import (
    alpha_panel,
    composition_panel,
    effect_panel,
    pcoa_panel,
    rarefaction_panel,
    write_panels,
)


def _root(document: str):
    return ET.fromstring(document)


def _texts(root) -> list[tuple[float, float, str]]:
    return [(float(el.get("x")), float(el.get("y")), el.text or "")
            for el in root.iter() if el.tag.endswith("text")]


def test_every_text_fits_inside_the_canvas() -> None:
    """A label that falls off the page is the same as no label."""
    rng = np.random.default_rng(2)
    groups = {f"level {index}": list(rng.normal(5, 0.6, 20)) for index in range(6)}
    documents = [
        alpha_panel(groups, "shannon", title_text="Shannon diversity by a long factor name"),
        alpha_panel(groups, "shannon", title_text="Shannon diversity", mode="points"),
        pcoa_panel(rng.normal(size=(60, 2)), [f"level {i % 5}" for i in range(60)],
                   explained=[0.31, 0.18], title_text="PCoA of Aitchison distance by treatment"),
        composition_panel({f"s{i:03d}": {"a": 0.6, "b": 0.4} for i in range(90)},
                          ["a", "b"], title_text="Composition at phylum level"),
        rarefaction_panel({f"sample {i}": [float(v) for v in np.linspace(50, 400, 8)]
                           for i in range(20)}, list(np.linspace(100, 4000, 8)),
                          title_text="Rarefaction curves"),
    ]
    for document in documents:
        root = _root(document)
        width, height = float(root.get("width")), float(root.get("height"))
        for x, y, value in _texts(root):
            assert 0 <= x <= width, (value, x, width)
            assert 0 <= y <= height, (value, y, height)


def test_pcoa_panel_is_square_and_keeps_the_axes_equal() -> None:
    rng = np.random.default_rng(5)
    document = pcoa_panel(rng.normal(size=(30, 2)), ["a", "b"] * 15, explained=[0.4, 0.2])
    root = _root(document)
    panels = [el for el in root.iter() if el.tag.endswith("rect") and el.get("stroke")]
    assert len(panels) == 1
    assert float(panels[0].get("width")) == float(panels[0].get("height"))


def test_explained_variance_appears_on_the_axes() -> None:
    rng = np.random.default_rng(7)
    document = pcoa_panel(rng.normal(size=(30, 2)), ["a", "b"] * 15, explained=[0.545, 0.169])
    values = [value for _, _, value in _texts(_root(document))]
    assert any("54.5%" in value for value in values)
    assert any("16.9%" in value for value in values)


def test_composition_bars_sum_to_one() -> None:
    composition = {"s1": {"a": 0.5, "b": 0.3, "Other": 0.2}, "s2": {"a": 0.1, "b": 0.9}}
    document = composition_panel(composition, ["a", "b", "Other"])
    root = _root(document)
    bars = [el for el in root.iter() if el.tag.endswith("rect") and el.get("height")
            and el.get("fill") not in (None, "#ffffff")]
    panels = [el for el in root.iter() if el.tag.endswith("rect") and el.get("stroke")]
    panel_height = float(panels[0].get("height"))
    drawn = sum(float(el.get("height")) for el in bars if el.get("width") != panels[0].get("width"))
    assert abs(drawn / panel_height - 2.0) < 0.02  # two samples, each a full bar


def test_key_wraps_into_columns_rather_than_running_off() -> None:
    style = Style()
    layout = key_layout([f"entry {index}" for index in range(40)], style=style, height=420)
    assert layout.columns > 1
    assert layout.rows * layout.columns >= 40


def test_wrap_never_loses_a_word() -> None:
    text = "community composition of the phyllosphere across drought treatments"
    lines = wrap(text, 250, 28.0)
    assert " ".join(lines).split() == text.split()
    assert all(len(line) > 0 for line in lines)


def test_write_panels_writes_one_svg_per_panel(tmp_path) -> None:
    rng = np.random.default_rng(11)
    document = pcoa_panel(rng.normal(size=(20, 2)), ["a", "b"] * 10)
    written = write_panels(tmp_path, {"pcoa": document})
    assert written["pcoa"].exists()
    assert written["pcoa"].read_text().startswith("<svg")


def test_effect_panel_keeps_labels_inside_and_separates_metrics() -> None:
    rows = [
        {"factor": "environment_term", "levels": 2,
         "metrics": {"aitchison": {"r2": 0.055, "p": 0.005},
                     "bray-curtis": {"r2": 0.055, "p": 0.005},
                     "jaccard": {"r2": 0.032, "p": 0.2}}},
        {"factor": "a_very_long_qc_column_name", "levels": 3,
         "metrics": {"aitchison": {"r2": 0.12, "p": 0.005},
                     "bray-curtis": {"r2": 0.24, "p": 0.005},
                     "jaccard": {"r2": 0.32, "p": 0.005}}},
    ]
    root = _root(effect_panel(rows, ["aitchison", "bray-curtis", "jaccard"]))
    width, height = float(root.get("width")), float(root.get("height"))
    for x, y, value in _texts(root):
        assert 0 <= x <= width, (value, x)
        assert 0 <= y <= height, (value, y)
    markers = [el for el in root.iter() if el.tag.endswith("circle")
               and float(el.get("r")) >= 6.0]
    hollow = [el for el in markers if el.get("fill") == "none"]
    assert len(markers) == 6 and len(hollow) == 1  # the non-significant jaccard marker
