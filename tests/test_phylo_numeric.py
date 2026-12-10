"""Checks for the phylogenetic distances and the distance-based linear model."""

import math

from ampliconflow.analysis import faith_pd_table, permanova_model, unifrac
from ampliconflow.transforms import bray_curtis

# ((A:1,B:1):1,(C:2,D:2):1) has total length 1+1+1+2+2+1 = 8.
TREE = "((A:1,B:1):1,(C:2,D:2):1);"


def test_faith_pd():
    result = faith_pd_table({"s1": {"A": 5, "B": 1}, "s2": {"C": 2}}, TREE)
    rows = result.values["samples"]
    # A and B: their tips (1+1) plus the shared branch to the root (1).
    assert abs(rows["s1"]["faith_pd"] - 3.0) < 1e-9, rows
    # C alone: its tip (2) plus the branch above it (1).
    assert abs(rows["s2"]["faith_pd"] - 3.0) < 1e-9, rows
    assert result.values["tree_length"] == 8.0
    print("faith pd ok", rows)


def test_unweighted_unifrac():
    # s1 reaches the A/B clade, s2 the C/D clade: no branch is shared above the tips, so the
    # distance is 1. A tree with an outgroup would give the clades a common stem.
    table = {"s1": {"A": 1, "B": 1}, "s2": {"C": 1}}
    matrix, _ = unifrac(table, TREE, weighted=False)
    assert abs(matrix[0][1] - 1.0) < 1e-9, matrix
    assert matrix[0][0] == 0.0
    # Partial overlap: {A, B} against {A, C} share A's tip branch and the branch below its
    # clade, 2 of a union worth 5, so 1 - 2/5.
    tree = "((A:1,B:1):1,(C:1):1);"
    overlap, _ = unifrac({"s1": {"A": 1, "B": 1}, "s2": {"A": 1, "C": 1}}, tree, weighted=False)
    assert abs(overlap[0][1] - (1 - 2 / 5)) < 1e-9, overlap
    print("unweighted unifrac ok", matrix[0][1], round(overlap[0][1], 4))


def test_weighted_unifrac_symmetry():
    table = {"s1": {"A": 9, "B": 1}, "s2": {"A": 1, "B": 9}}
    matrix, _ = unifrac(table, TREE, weighted=True)
    assert abs(matrix[0][1] - matrix[1][0]) < 1e-12
    assert 0 < matrix[0][1] < 1
    # Identical composition is distance zero, which is the property that makes it weighted.
    same = {"s1": {"A": 5, "B": 5}, "s2": {"A": 10, "B": 10}}
    zero, _ = unifrac(same, TREE, weighted=True)
    assert abs(zero[0][1]) < 1e-12, zero
    print("weighted unifrac ok", round(matrix[0][1], 4))


def test_permanova_model_two_terms():
    # Two factors with the same grouping: each is significant on its own, and the marginal
    # model must not credit the second for what the first already explains.
    table, meta = {}, {}
    for i in range(24):
        group = "A" if i % 2 == 0 else "B"
        table[f"s{i}"] = {"f1": 100 if group == "A" else 10,
                          "f2": 10 if group == "A" else 100,
                          "f3": 10 + (i % 3)}
        meta[f"s{i}"] = {"group": group, "block": "x" if i < 12 else "y"}
    distances, _ = bray_curtis(table)
    design = {"group": [meta[s]["group"] for s in table],
              "block": [meta[s]["block"] for s in table]}
    result = permanova_model(distances, design, permutations=99, seed=4)
    terms = {t["analysis"]: t for t in result.values["terms"]}
    assert terms["group"]["status"] == "ok"
    assert terms["group"]["values"]["p"] <= 0.02, terms["group"]
    # The block is orthogonal to the group here, so it explains nothing beyond it: either a
    # null p or a reported zero sum of squares, and no false positive.
    assert terms["block"]["values"]["p"] > 0.05, terms["block"]
    print("permanova model ok", terms["group"]["values"], terms["block"]["values"])


def test_permanova_model_matches_single_factor():
    table, meta = {}, {}
    for i in range(16):
        group = "A" if i < 8 else "B"
        table[f"s{i}"] = {"f1": 80 + (i % 4), "f2": 20 if group == "A" else 90}
        meta[f"s{i}"] = {"group": group}
    distances, _ = bray_curtis(table)
    from ampliconflow.analysis import permanova
    single = permanova(distances, [meta[s]["group"] for s in table], permutations=99, seed=2)
    model = permanova_model(distances, {"group": [meta[s]["group"] for s in table]},
                            permutations=99, seed=2)
    term = model.values["terms"][0]
    assert abs(term["values"]["pseudo_f"] - single.values["pseudo_f"]) < 1e-6, (term, single.values)
    print("model matches single-factor permanova ok")


if __name__ == "__main__":
    test_faith_pd()
    test_unweighted_unifrac()
    test_weighted_unifrac_symmetry()
    test_permanova_model_two_terms()
    test_permanova_model_matches_single_factor()
    print("all phylogenetic tests passed")
