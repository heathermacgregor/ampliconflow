"""Tree handling, Faith's PD and UniFrac, against hand-computed answers."""

from __future__ import annotations

import numpy as np
import pytest

from ampliconflow.downstream.phylogenetic import (
    faith_pd,
    phylo_covariance,
    prune_to_tips,
    read_newick,
    tree_tips,
    unifrac_unweighted,
    unifrac_weighted,
)

TREE = "((A:1,B:1):1,(C:1,D:1):1);"


def tree() -> dict:
    return read_newick(TREE)


def test_faith_pd_hand_values() -> None:
    assert faith_pd(tree(), {"A", "B"}) == 3.0  # 1 + 1 for the sisters, 1 for their stem
    assert faith_pd(tree(), {"A"}) == 2.0  # one tip still has its branch to the root
    assert faith_pd(tree(), {"A", "C"}) == 4.0
    assert faith_pd(tree(), {"A", "B", "C", "D"}) == 6.0
    assert faith_pd(tree(), set()) == 0.0


def test_prune_keeps_the_root_stem() -> None:
    pruned = prune_to_tips(tree(), {"A"})
    assert pruned is not None
    assert tree_tips(pruned) == {"A"}
    assert faith_pd(pruned, {"A"}) == 2.0  # the branch to the root survives


def test_prune_folds_unlabelled_internal_nodes() -> None:
    pruned = prune_to_tips(tree(), {"A", "B", "C"})
    assert tree_tips(pruned) == {"A", "B", "C"}
    assert faith_pd(pruned, {"A", "B", "C"}) == 5.0  # C:1 plus its stem:1


def test_unifrac_identical_and_disjoint() -> None:
    assert unifrac_unweighted(tree(), {"A": 5}, {"A": 5})["distance"] == 0.0
    assert unifrac_unweighted(tree(), {"A": 1, "B": 1}, {"C": 1})["distance"] == 1.0
    assert unifrac_weighted(tree(), {"A": 5, "B": 5}, {"A": 5, "B": 5})["distance"] == 0.0
    assert unifrac_weighted(tree(), {"A": 1, "B": 1}, {"C": 1})["distance"] == 1.0


def test_unifrac_partial_overlap() -> None:
    shared_tip = unifrac_unweighted(tree(), {"A": 1, "B": 1}, {"A": 1, "C": 1})["distance"]
    assert shared_tip == pytest.approx(0.6, abs=1e-6)  # 3 unshared of 5 total
    weighted = unifrac_weighted(tree(), {"A": 3, "B": 1}, {"A": 1, "B": 1})["distance"]
    assert 0 < weighted < 1


def test_unifrac_handles_an_empty_community() -> None:
    out = unifrac_unweighted(tree(), {}, {"A": 1})
    assert out["available"] is True
    assert out["distance"] == 1.0  # nothing shared with a community that has features
    both = unifrac_unweighted(tree(), {}, {})
    assert both["available"] is False
    assert "observed feature" in both["reason"]


def test_covariance_from_the_tree() -> None:
    cov = phylo_covariance(tree(), ["A", "B", "C", "D"])
    assert cov.shape == (4, 4)
    assert np.allclose(cov, cov.T)
    assert cov.diagonal().tolist() == [2.0, 2.0, 2.0, 2.0]
    assert cov[0, 1] == 1.0  # sisters share their stem
    assert cov[0, 2] == 0.0  # opposite clades share nothing
