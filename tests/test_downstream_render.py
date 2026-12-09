"""Rendering a release: panels come from the release, and a missing factor is named."""

from __future__ import annotations

import xml.etree.ElementTree as ET
from types import SimpleNamespace

import numpy as np
import pandas as pd

from ampliconflow.downstream.render import render_panels


def _context(factor: bool = True):
    rng = np.random.default_rng(4)
    samples = pd.DataFrame({
        "sample_accession": [f"S{i:02d}" for i in range(12)],
        "environment_term": ["soil"] * 6 + ["roots"] * 6,
    })
    counts = rng.poisson(40, size=(12, 10)).astype(float)
    features = [f"f{i}" for i in range(10)]
    taxonomy = {feature: {"phylum": ["Ascomycota", "Basidiomycota"][index % 2]}
                for index, feature in enumerate(features)}
    if not factor:
        samples = samples[["sample_accession"]]
    return SimpleNamespace(samples=samples, counts=counts, features=features,
                           taxonomy=taxonomy, n_samples=12, n_features=10,
                           release=None)


def test_render_writes_every_panel_it_can_draw(tmp_path) -> None:
    rendered = render_panels(_context(), tmp_path, metrics=("observed", "shannon"))
    assert rendered.skipped == {}
    for name in ("alpha_observed", "alpha_shannon", "beta_pcoa", "composition_phylum"):
        assert name in rendered.written
        root = ET.parse(rendered.written[name]).getroot()
        assert root.get("width") and root.get("height")


def test_alpha_panels_state_the_depth_they_used(tmp_path) -> None:
    rendered = render_panels(_context(), tmp_path, metrics=("observed",))
    document = rendered.written["alpha_observed"].read_text()
    assert "rarefied to" in document


def test_no_grouping_column_skips_the_ordination_with_a_reason(tmp_path) -> None:
    rendered = render_panels(_context(factor=False), tmp_path, metrics=("observed",))
    assert "beta_pcoa" not in rendered.written
    assert "beta_pcoa" in rendered.skipped
    assert "grouping" in rendered.skipped["beta_pcoa"]


def test_composition_panel_names_the_level(tmp_path) -> None:
    rendered = render_panels(_context(), tmp_path, metrics=("observed",))
    document = rendered.written["composition_phylum"].read_text()
    assert "phylum" in document.lower()
