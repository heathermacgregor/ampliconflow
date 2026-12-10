"""Numeric checks for the downstream statistics."""

import math
import random

from ampliconflow.analysis import (ALPHA_CATEGORIES, alpha_diversity, analyse, beta_rarefaction,
                      fisher_alpha, group_tests, jaccard, levins_niche_breadth,
                      niche_overlap, pca, pcoa, permanova, permdisp, rarefaction_curve)
from ampliconflow.transforms import bray_curtis


def test_pcoa_line():
    # Three points on a line: the first axis must carry all the variance.
    d = [[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]]
    result = pcoa(d)
    assert result.status == "ok"
    explained = result.values["explained"]
    assert abs(explained[0] - 1.0) < 1e-6, explained
    coords = result.values["coordinates"]
    assert abs(coords[0][0] + coords[2][0]) < 1e-6, coords
    print("pcoa line ok", explained[:2])


def _two_block_table(seed=1, groups=(6, 6), spread=1.0):
    random.seed(seed)
    table, meta = {}, {}
    for index in range(sum(groups)):
        group = "A" if index < groups[0] else "B"
        sample = f"s{index}"
        base = {"f1": 100, "f2": 100, "f3": 10} if group == "A" else {"f1": 10, "f2": 10, "f3": 100}
        # Jitter every sample, otherwise identical compositions give zero within-group
        # distance and PERMANOVA is undefined rather than significant.
        low, high = (0.2, 3.0) if (group == "B" and spread > 1) else (0.85, 1.15)
        base = {k: max(1, int(v * random.uniform(low, high))) for k, v in base.items()}
        table[sample] = base
        meta[sample] = {"group": group}
    return table, meta


def test_permanova_separation():
    table, meta = _two_block_table()
    distances, _ = bray_curtis(table)
    labels = [meta[s]["group"] for s in table]
    result = permanova(distances, labels, permutations=199)
    assert result.status == "ok"
    assert result.values["p"] <= 0.01, result.values
    assert result.values["r2"] > 0.5, result.values
    print("permanova separated ok", result.values)


def test_permanova_null():
    random.seed(3)
    table = {f"s{i}": {"f1": random.randint(1, 50), "f2": random.randint(1, 50)} for i in range(12)}
    labels = ["A"] * 6 + ["B"] * 6
    distances, _ = bray_curtis(table)
    result = permanova(distances, labels, permutations=199)
    assert result.values["p"] > 0.05, result.values
    print("permanova null ok", result.values["p"])


def test_permdisp():
    # Two groups with the same mean composition, one spread and one tight. Equal jitter on
    # different mean compositions does not give equal dispersion in Bray-Curtis space, so
    # the case is built directly rather than assumed from the generator.
    table, meta = {}, {}
    rng = random.Random(11)
    for i in range(20):
        table[f"spread{i}"] = {"f1": 50 + rng.randint(-20, 20), "f2": 50 + rng.randint(-20, 20)}
        meta[f"spread{i}"] = {"group": "spread"}
    for i in range(20):
        table[f"tight{i}"] = {"f1": 50, "f2": 50}
        meta[f"tight{i}"] = {"group": "tight"}
    labels = [meta[s]["group"] for s in table]
    distances, _ = bray_curtis(table)
    result = permdisp(distances, labels, permutations=199)
    assert result.status == "ok"
    means = result.values["mean_distance_to_centroid"]
    assert means["spread"] > means["tight"], means
    assert result.values["p"] <= 0.01, result.values
    print("permdisp ok", result.values["f"], result.values["p"], means)


def test_alpha_known():
    # Two equally common features: H = ln 2, Simpson = 0.5, Pielou = 1.
    result = alpha_diversity({"a": {"f1": 5, "f2": 5}})
    row = result.values["samples"]["a"]
    assert abs(row["shannon"] - math.log(2)) < 1e-6, row
    assert abs(row["simpson"] - 0.5) < 1e-6, row
    assert abs(row["pielou"] - 1.0) < 1e-6, row
    assert row["observed"] == 2
    # One feature only: no diversity, and Chao1 inflates by the singleton correction.
    single = alpha_diversity({"b": {"f1": 10}}).values["samples"]["b"]
    assert single["shannon"] == 0.0 and single["simpson"] == 0.0
    # Chao1 counts features seen once, not reads: one feature seen 10 times is simply one.
    assert single["chao1"] == 1.0, single
    # Ten features each seen once: S=10, f1=10, f2=0, so 10 + 10*9/2 = 55.
    singletons = {f"f{i}": 1 for i in range(10)}
    many = alpha_diversity({"c": singletons}).values["samples"]["c"]
    assert many["chao1"] == 55.0, many
    print("alpha known ok", row["shannon"], single["chao1"], many["chao1"])


def test_alpha_rarefaction():
    table = {"deep": {"f1": 100, "f2": 100, "f3": 1}, "shallow": {"f1": 10, "f2": 10, "f3": 1}}
    result = alpha_diversity(table, rarefy="min", seed=7)
    assert result.values["rarefaction_depth"] == 21, result.values["rarefaction_depth"]
    assert result.values["samples"]["deep"]["reads_used"] == 21
    assert result.values["samples"]["shallow"]["reads_used"] == 21
    print("alpha rarefaction ok", result.values["rarefaction_depth"])


def test_coverage_and_dominance():
    result = alpha_diversity({"a": {"f1": 1, "f2": 1, "f3": 8}})
    row = result.values["samples"]["a"]
    # Good's coverage: two singletons out of ten reads, so 0.8.
    assert abs(row["goods_coverage"] - 0.8) < 1e-9, row
    assert abs(row["berger_parker"] - 0.8) < 1e-9, row
    perfect = alpha_diversity({"b": {"f1": 5, "f2": 5}}).values["samples"]["b"]
    assert perfect["goods_coverage"] == 1.0
    print("coverage and dominance ok", row["goods_coverage"], row["berger_parker"])


def test_jaccard():
    table = {"a": {"f1": 5, "f2": 5, "f3": 0}, "b": {"f1": 1, "f2": 0, "f3": 9}}
    distances, _ = jaccard(table)
    # Shared {f1} of union {f1, f2, f3}: 1 - 1/3.
    assert abs(distances[0][1] - (1 - 1 / 3)) < 1e-12, distances
    assert distances[0][0] == 0.0
    print("jaccard ok", distances[0][1])


def test_rarefaction_curve():
    result = rarefaction_curve({"a": {"f1": 10, "f2": 10}}, depths=[5, 10, 20], seed=3)
    curve = result.values["curves"]["a"]
    assert curve[0] <= curve[1] <= curve[2], curve
    assert curve[-1] == 2.0, curve
    print("rarefaction curve ok", curve)


def test_fisher_alpha():
    # One feature is not amenable: fewer features than reads squared, alpha stays small.
    assert fisher_alpha(1, 10) == 0.0
    # Verify the solution rather than a remembered number: a must satisfy a ln(1+N/a) = S.
    value = fisher_alpha(10, 100)
    residual = value * math.log1p(100 / value) - 10
    assert abs(residual) < 1e-6, (value, residual)
    print("fisher alpha ok", round(value, 4))


def test_group_tests_two_levels():
    table, meta = _two_block_table(groups=(8, 8))
    alpha = alpha_diversity(table, rarefy="min")
    result = group_tests(alpha, meta, "group")
    assert result.status == "ok"
    shannon = [t for t in result.values["tests"] if t["metric"] == "shannon"][0]
    assert "t_p" in shannon and "u_p" in shannon and "cohens_d" in shannon
    print("group tests 2 levels ok", shannon["t_p"], shannon["u_p"])


def test_group_tests_three_levels():
    table = {f"s{i}": {"f1": 10 + i, "f2": 20 - i} for i in range(12)}
    meta = {s: {"group": ["A", "B", "C"][i % 3]} for i, s in enumerate(table)}
    alpha = alpha_diversity(table, rarefy="min")
    result = group_tests(alpha, meta, "group")
    assert result.status == "ok"
    entry = [t for t in result.values["tests"] if t["metric"] == "observed"][0]
    assert "f_p" in entry and "h_p" in entry and "eta_squared" in entry
    assert all("p_adjusted" in t for t in result.values["tests"])
    # A metric with zero variance must not serialise as NaN.
    assert all(not (isinstance(v, float) and v != v) for t in result.values["tests"] for v in t.values())
    print("group tests 3 levels ok", entry["f_p"], entry["h_p"])


def test_alpha_categories():
    assert "shannon" in ALPHA_CATEGORIES["diversity"]
    assert "chao1" in ALPHA_CATEGORIES["richness"]
    assert "berger_parker" in ALPHA_CATEGORIES["dominance"]
    assert "pielou" in ALPHA_CATEGORIES["evenness"]
    print("alpha categories ok")


def test_pca_ordering():
    # Two blocks of samples with different compositions: the first component must carry
    # most of the variance and separate them.
    table = {f"a{i}": {"f1": 90, "f2": 10} for i in range(5)}
    table.update({f"b{i}": {"f1": 10, "f2": 90} for i in range(5)})
    result = pca(table)
    assert result.status == "ok"
    explained = result.values["explained"]
    assert explained[0] > 0.8, explained
    scores = result.values["scores"]
    first = [row[0] for row in scores]
    assert max(first[:5]) < min(first[5:]), first
    print("pca ok", explained[:2])


def test_levins():
    table = {"s1": {"even": 5, "lonely": 9}, "s2": {"even": 5}, "s3": {"even": 5},
             "s4": {"even": 5}}
    result = levins_niche_breadth(table)
    rows = result.values["levins_B"]
    # Spread evenly across four samples: B = 4, standardised 1.
    assert abs(rows["even"] - 4.0) < 1e-9, rows
    assert abs(result.values["levins_standardised"]["even"] - 1.0) < 1e-9
    # Confined to one sample: B = 1, standardised 0.
    assert abs(rows["lonely"] - 1.0) < 1e-9, rows
    assert abs(result.values["levins_standardised"]["lonely"]) < 1e-9
    print("levins ok", rows)


def test_beta_rarefaction():
    table = {"a": {"f1": 50, "f2": 50}, "b": {"f1": 100, "f2": 100}}
    # Identical composition at different depth: rarefying to 20 reads adds sampling noise,
    # so the average is small, not exactly zero. A different composition must be far larger.
    result = beta_rarefaction(table, depth=20, replicates=5, seed=2)
    assert result.status == "ok", result.reason
    matrix = result.values["distances"]
    assert matrix[0][1] < 0.15, matrix
    other = beta_rarefaction({"a": {"f1": 50, "f2": 50}, "b": {"f1": 1, "f2": 99}},
                             depth=20, replicates=5, seed=2)
    assert other.values["distances"][0][1] > 0.5, other.values
    print("beta rarefaction ok", result.params["depth"], result.params["replicates"])


def test_niche_overlap():
    table = {"s1": {"f1": 5, "f2": 5}, "s2": {"f1": 10, "f2": 10}}
    result = niche_overlap(table)
    pair = result.values["pairs"][0]
    # Same proportional use of both samples: Pianka overlap is 1.
    assert abs(pair["pianka"] - 1.0) < 1e-6, pair
    print("niche overlap ok", pair)


def test_gates():
    table = {f"s{i}": {"f1": 10, "f2": 5} for i in range(5)}
    meta = {s: {"group": "A" if i < 3 else "B"} for i, s in enumerate(table)}
    results = analyse(table, meta, factors=["group"])
    assert all(r.status == "not_run" for r in results), [r.as_dict() for r in results]
    print("gate ok", results[0].reason)


def test_analyse_full():
    table, meta = _two_block_table()
    results = analyse(table, meta, factors=["group"], permutations=199)
    names = [r.name for r in results]
    assert "pcoa" in names
    perm = [r for r in results if r.name == "permanova" and r.params.get("factor") == "group"]
    assert perm and perm[0].status == "ok"
    assert perm[0].values["p"] <= 0.01
    print("analyse ok", names)


if __name__ == "__main__":
    test_beta_rarefaction()
    test_niche_overlap()
    test_pca_ordering()
    test_levins()
    test_alpha_categories()
    test_fisher_alpha()
    test_group_tests_two_levels()
    test_group_tests_three_levels()
    test_coverage_and_dominance()
    test_jaccard()
    test_rarefaction_curve()
    test_alpha_known()
    test_alpha_rarefaction()
    test_pcoa_line()
    test_permanova_separation()
    test_permanova_null()
    test_permdisp()
    test_gates()
    test_analyse_full()
    print("all analysis tests passed")
