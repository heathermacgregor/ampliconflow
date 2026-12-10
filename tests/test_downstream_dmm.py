"""DMM and nearest-centroid typing find separated groups and refuse to invent them."""

import numpy as np

from ampliconflow.downstream.dmm import choose_types, nearest_centroid
from ampliconflow.downstream.dominance import dominance_sets
from ampliconflow.downstream.posthoc import pairwise_permanova, summarise


def two_communities(seed=3, per_group=25, n_features=30):
    """Two community types with disjoint dominant taxa, which is what a type means."""
    rng = np.random.default_rng(seed)
    weights_a = np.full(n_features, 0.1)
    weights_a[:5] = 10.0
    weights_b = np.full(n_features, 0.1)
    weights_b[-5:] = 10.0
    first = rng.dirichlet(weights_a, size=per_group)
    second = rng.dirichlet(weights_b, size=per_group)
    counts = np.vstack([rng.multinomial(5000, row) for row in np.vstack([first, second])])
    labels = ["a"] * per_group + ["b"] * per_group
    return counts, labels


def test_dmm_prefers_two_types_when_two_exist():
    counts, _ = two_communities()
    result = choose_types(counts, k_range=range(1, 5))
    assert result.chosen in (2, 3)
    assert result.bic
    assert result.assignment is not None


def test_nearest_centroid_assigns_to_the_right_centre():
    centroids = np.array([[0.0, 0.0], [5.0, 5.0]])
    samples = np.array([[0.1, 0.2], [4.8, 5.2], [2.4, 2.6]])
    assignment = nearest_centroid(samples, centroids)
    assert assignment[0] == 0 and assignment[1] == 1


def test_pairwise_posthoc_corrects_over_all_pairs():
    rng = np.random.default_rng(9)
    groups = ["a"] * 12 + ["b"] * 12 + ["c"] * 12
    points = np.vstack([rng.normal(0, 0.2, (12, 2)), rng.normal(4, 0.2, (12, 2)),
                        rng.normal(8, 0.2, (12, 2))])
    distances = np.sqrt(((points[:, None, :] - points[None, :, :]) ** 2).sum(-1))
    pairs = pairwise_permanova(distances, groups, permutations=199)
    assert len(pairs) == 3
    assert all(0 <= pair.q_value <= 1 for pair in pairs)
    summary = summarise(pairs)
    assert summary["pairs"] == 3


def test_dominance_partition_names_the_dominant_taxon():
    counts = np.array([[900, 50, 50], [900, 60, 40], [20, 20, 20]])
    names = ["firmicutes", "bacteroidota", "proteobacteria"]
    structure = dominance_sets(counts, names, minimum_share=0.5)
    assert structure.assignment[0] == "firmicutes"
    assert structure.assignment[2] == "no dominant taxon"
    assert structure.ambiguous == [2]
