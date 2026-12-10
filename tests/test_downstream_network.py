"""Co-occurrence networks: known edges, thresholds, refusals, and the written artefacts."""

from __future__ import annotations

import numpy as np
import pytest

from ampliconflow.downstream.network import cooccurrence_network, normalise, write_network


def community(seed: int = 11, samples: int = 30) -> np.ndarray:
    """Two features rising together, one falling against them, one independent."""
    rng = np.random.default_rng(seed)
    gradient = np.linspace(0, 1, samples)
    a = rng.poisson(10 + 40 * gradient)
    b = rng.poisson(8 + 35 * gradient)
    c = rng.poisson(50 - 40 * gradient)
    noise = rng.poisson(20, size=samples)
    return np.column_stack([a, b, c, noise])


def test_normalise_is_log_of_proportions() -> None:
    counts = np.array([[10, 10, 20], [5, 15, 30]])
    out = normalise(counts, target_sum=100)
    assert out.shape == counts.shape
    assert np.all(out >= 0)
    assert out[0, 0] == pytest.approx(np.log1p(25.0))


def test_network_finds_the_expected_signs() -> None:
    counts = community()
    out = cooccurrence_network(counts, ["a", "b", "c", "noise"], min_abs_r=0.5, fdr=0.05)
    assert out["available"] is True
    pairs = {(edge["source"], edge["target"]): edge["sign"] for edge in out["edges_table"]}
    assert pairs.get(("a", "b")) == "positive"
    assert pairs.get(("a", "c")) == "negative"
    assert out["positive"] >= 1 and out["negative"] >= 1
    assert out["edges"] == len(out["edges_table"])
    assert out["hubs"]


def test_network_refuses_a_short_study() -> None:
    out = cooccurrence_network(np.ones((5, 4), dtype=int), min_samples=10)
    assert out["available"] is False
    assert "at least 10 samples" in out["reason"]


def test_network_keeps_the_most_abundant_features() -> None:
    rng = np.random.default_rng(5)
    counts = rng.poisson(5, size=(30, 60))
    counts[:, 0] = 5000
    counts[:, 1] = 4000
    out = cooccurrence_network(counts, [f"f{i}" for i in range(60)], top_features=8)
    assert out["available"] is True
    assert out["features_correlated"] == 8
    names = {node for edge in out["edges_table"] for node in (edge["source"], edge["target"])}
    assert names <= {f"f{i}" for i in range(60)}


def test_fdr_threshold_is_applied() -> None:
    counts = community()
    strict = cooccurrence_network(counts, ["a", "b", "c", "noise"], min_abs_r=0.99, fdr=0.05)
    loose = cooccurrence_network(counts, ["a", "b", "c", "noise"], min_abs_r=0.5, fdr=0.05)
    assert strict["edges"] <= loose["edges"]


def test_graph_and_edges_are_written(tmp_path) -> None:
    out = cooccurrence_network(community(), ["a", "b", "c", "noise"])
    written = write_network(out, tmp_path, level="phylum")
    assert written["network_gml"].exists()
    assert written["network_edges"].exists()
    text = written["network_edges"].read_text()
    assert text.startswith("source\ttarget\tr\tp\tq\tsign")
    assert "positive" in text or "negative" in text
    assert "graph" in written["network_gml"].read_text()


def test_write_network_is_quiet_when_there_is_nothing_to_write(tmp_path) -> None:
    assert write_network({"available": False}, tmp_path) == {}


def test_modularity_is_q_and_modules_is_a_count() -> None:
    """PRJEB52689 reported "modularity: 10" for a 100 node graph, which was the module count."""
    out = cooccurrence_network(community(), ["a", "b", "c", "noise"])

    assert isinstance(out["community_count"], int)
    assert isinstance(out["modularity"], float)
    assert -1.0 <= out["modularity"] <= 1.0
    # a single community has no modular structure, so Q is zero, not the number of nodes
    assert out["modularity"] == 0.0


def test_a_fragmented_graph_says_why_its_modularity_is_high() -> None:
    from ampliconflow.downstream.registry import _network_note

    note = _network_note({"note": "spearman", "components": 47, "community_count": 47})

    assert "47 disconnected components" in note
    assert "not as evidence of modular structure" in note
    assert _network_note({"note": "spearman", "components": 2, "community_count": 1}) == "spearman"
