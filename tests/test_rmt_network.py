"""Tests for the RMT network module.

The verdict is the part that can be silently wrong: a low modularity reported as "communities"
is how a null result gets published as structure. These tests pin the verdict and the caveat.
"""

import numpy as np

from ampliconflow.network_rmt import rmt_network, structure


def _blocked_counts(n=120, p=60, seed=3):
    generator = np.random.default_rng(seed)
    counts = {}
    for i in range(n):
        group = i % 3
        row = {}
        for j in range(p):
            block = j // (p // 3)
            mean = 25 if block == group else 2
            row[f"f{j}"] = int(generator.poisson(mean))
        counts[f"s{i}"] = row
    return counts


def test_network_builds_and_reports():
    result = rmt_network(_blocked_counts(), max_nodes=60)
    assert result.status == "ok", result.reason
    values = result.values
    assert values["nodes"] == 60
    assert values["edges"] > 0
    assert 0 < values["r_threshold"] <= 1
    # The null percentile is always reported next to the effect-size cut.
    assert "null_r_p95" in values


def test_structure_verdict_fields():
    result = rmt_network(_blocked_counts(), max_nodes=60)
    summary = structure(result, method="louvain")
    assert summary["nodes"] == 60
    assert isinstance(summary["modularity"], float)
    assert summary["verdict"] in {"modular", "weakly modular", "not modular",
                                  "core-periphery: one dominant group, low modularity"}
    assert isinstance(summary["communities_interpretable"], bool)
    # A caveat string must accompany a non-interpretable partition.
    if not summary["communities_interpretable"]:
        assert summary["caveat"]
        assert "below 0.3" in summary["caveat"]


def test_noise_network_is_not_called_modular():
    """Independent features must not be reported as a modular community structure."""
    generator = np.random.default_rng(11)
    counts = {f"s{i}": {f"f{j}": int(generator.poisson(5)) for j in range(40)}
              for i in range(200)}
    result = rmt_network(counts, max_nodes=40, min_abs_r=0.5)
    summary = structure(result, method="louvain")
    assert summary["verdict"] in {"not modular", "no connected structure",
                                  "core-periphery: one dominant group, low modularity"}
    if summary["modularity"] < 0.3:
        assert summary["communities_interpretable"] is False
