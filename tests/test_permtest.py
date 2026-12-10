import numpy as np
from ampliconflow.enrich.permtest import permanova


def _blobs():
    rng = np.random.default_rng(1)
    a = rng.normal(0, 0.05, (8, 2))
    b = rng.normal(1.0, 0.05, (8, 2))
    pts = np.vstack([a, b])
    D = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)
    labels = ["a"] * 8 + ["b"] * 8
    return D, labels


def test_separated_groups_give_a_small_p():
    D, labels = _blobs()
    r = permanova(D, labels, permutations=199)
    assert r["status"] == "computed"
    assert r["p"] < 0.02 and r["F"] > 5 and r["R2"] > 0.5


def test_the_same_labels_shuffled_lose_the_signal():
    D, _ = _blobs()
    labels = ["a", "b"] * 8
    r = permanova(D, labels, permutations=199)
    assert r["p"] > 0.05


def test_one_group_is_not_testable():
    D, _ = _blobs()
    assert permanova(D, ["a"] * 16)["status"] == "absent"
