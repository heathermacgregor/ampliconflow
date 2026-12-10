import numpy as np
from ampliconflow.downstream.differential import clr, differential


def test_clr_rows_sum_to_zero():
    x = np.array([[10, 20, 30], [1, 5, 100]], dtype=float)
    assert np.allclose(clr(x).sum(axis=1), 0, atol=1e-9)


def test_an_enriched_feature_is_recovered():
    rng = np.random.default_rng(0)
    base = rng.poisson(50, (20, 40)).astype(float)
    base[:10, 0] *= 12  # feature 0 enriched in group a
    groups = ["a"] * 10 + ["b"] * 10
    res = differential(base, [f"f{i}" for i in range(40)], groups, contrast=("a", "b"))
    assert res["status"] == "computed"
    top = res["table"][0]
    assert top["feature"] == "f0" and top["q"] < 0.01 and abs(top["log2_ratio"]) > 2


def test_rare_features_are_filtered_out():
    counts = np.zeros((12, 5))
    counts[:, 0] = 100
    groups = ["a"] * 6 + ["b"] * 6
    res = differential(counts, [f"f{i}" for i in range(5)], groups, contrast=("a", "b"))
    assert res["status"] == "absent"


def test_small_groups_are_not_tested():
    counts = np.ones((4, 3))
    res = differential(counts, ["a", "b", "c"], ["x", "x", "y", "y"], contrast=("x", "y"))
    assert res["status"] == "absent"
