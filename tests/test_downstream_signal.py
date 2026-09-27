"""Phylogenetic signal: lambda and K on traits whose answer is known by construction."""

from __future__ import annotations

import numpy as np

from ampliconflow.downstream.phylogenetic import phylo_covariance, read_newick
from ampliconflow.downstream.signal import blombergs_k, pagels_lambda

TREE = "(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1);"


def setup() -> tuple[list[str], np.ndarray]:
    tips = ["A", "B", "C", "D", "E", "F", "G", "H"]
    return tips, phylo_covariance(read_newick(TREE), tips)


def test_lambda_is_high_when_sisters_resemble_each_other() -> None:
    _, cov = setup()
    trait = np.array([1.0, 1.1, 2.0, 2.1, 5.0, 5.1, 6.0, 6.1])  # clumped by clade
    out = pagels_lambda(trait, cov, permutations=99)
    assert out["available"] is True
    assert out["lambda"] > 0.5
    assert out["log_likelihood"] > out["log_likelihood_at_zero"]


def test_lambda_is_low_for_scrambled_traits() -> None:
    _, cov = setup()
    trait = np.array([9.0, 1.0, 5.0, 2.0, 8.0, 3.0, 7.0, 4.0])  # no clade structure
    out = pagels_lambda(trait, cov, permutations=99)
    assert out["available"] is True
    assert out["lambda"] < 0.5


def test_lambda_refuses_a_tiny_trait_vector() -> None:
    _, cov = setup()
    out = pagels_lambda(np.array([1.0, 2.0]), cov[:2, :2])
    assert out["available"] is False
    assert "at least three" in out["reason"]


def test_blombergs_k_separates_clumped_from_scrambled() -> None:
    _, cov = setup()
    clumped = np.array([1.0, 1.1, 2.0, 2.1, 5.0, 5.1, 6.0, 6.1])
    scrambled = np.array([9.0, 1.0, 5.0, 2.0, 8.0, 3.0, 7.0, 4.0])
    good = blombergs_k(clumped, cov, permutations=99)
    poor = blombergs_k(scrambled, cov, permutations=99)
    assert good["available"] and poor["available"]
    assert good["k"] > poor["k"]
    assert good["k"] > 0.5
    assert 0 <= good["p"] <= 1


def test_blombergs_k_needs_three_tips() -> None:
    _, cov = setup()
    out = blombergs_k(np.array([1.0, 2.0]), cov[:2, :2])
    assert out["available"] is False
