"""Numeric checks for the downstream statistics."""

import math
import random

from analysis import analyse, pcoa, permanova, permdisp
from transforms import bray_curtis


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
    # With 6 per group the dispersion statistic is too noisy to bet on, so the sample size
    # is raised and the test compares the two F values as well as the p values.
    quiet, quiet_meta = _two_block_table(spread=1, groups=(20, 20))
    noisy, noisy_meta = _two_block_table(spread=3, groups=(20, 20))
    labels_q = [quiet_meta[s]["group"] for s in quiet]
    labels_n = [noisy_meta[s]["group"] for s in noisy]
    dq, _ = bray_curtis(quiet)
    dn, _ = bray_curtis(noisy)
    rq = permdisp(dq, labels_q, permutations=199)
    rn = permdisp(dn, labels_n, permutations=199)
    assert rn.values["f"] > rq.values["f"], (rq.values, rn.values)
    assert rq.values["p"] > 0.05, rq.values
    print("permdisp ok", rq.values["f"], rn.values["f"], rq.values["p"], rn.values["p"])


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
    test_pcoa_line()
    test_permanova_separation()
    test_permanova_null()
    test_permdisp()
    test_gates()
    test_analyse_full()
    print("all analysis tests passed")
