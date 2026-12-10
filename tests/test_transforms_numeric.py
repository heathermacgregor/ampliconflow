"""Numeric checks for the normalisations and compositional transforms."""

import math

from ampliconflow.transforms import (alr, clr, css, ilr, relative, rle, tmm, tss, bray_curtis,
                        prevalence_filter)


def test_tss():
    values, _ = tss({"a": {"f1": 1, "f2": 3}})
    assert abs(values["a"]["f1"] - 0.25) < 1e-12
    # TSS and relative are the same operation; this asserts they stay the same.
    other, _ = relative({"a": {"f1": 1, "f2": 3}})
    assert values == other
    print("tss ok")


def test_alr():
    values, _ = alr({"a": {"f1": 1, "f2": 4, "f3": 16}}, reference="f1")
    assert abs(values["a"]["f2"] - math.log(4)) < 1e-9
    assert abs(values["a"]["f3"] - math.log(16)) < 1e-9
    assert "f1" not in values["a"]
    print("alr ok")


def test_ilr_two_parts():
    # For two parts the Helmert basis gives 1/sqrt(2) * log(x1/x2).
    values, _ = ilr({"a": {"f1": 3, "f2": 1}})
    expected = math.sqrt(1 / 2) * math.log(3)
    assert abs(values["a"]["ilr1"] - expected) < 1e-9, values
    print("ilr ok")


def test_ilr_preserves_aitchison():
    table = {"a": {"f1": 5, "f2": 1, "f3": 2}, "b": {"f1": 1, "f2": 4, "f3": 1}}
    clr_values, _ = clr(table)
    ilr_values, _ = ilr(table)
    for a in table:
        for b in table:
            d_clr = math.sqrt(sum((clr_values[a][f] - clr_values[b][f]) ** 2 for f in clr_values[a]))
            d_ilr = math.sqrt(sum((ilr_values[a][f] - ilr_values[b][f]) ** 2
                                  for f in ilr_values[a]))
            assert abs(d_clr - d_ilr) < 1e-9, (d_clr, d_ilr)
    print("ilr preserves aitchison distance ok")


def test_size_factors_scale():
    # A pseudocount of 0.5 biases RLE on tiny libraries, so the counts are realistic: at
    # 1,000 reads the bias is under a percent, and the exact methods must be exact.
    base = {"a": {"f1": 1000, "f2": 2000, "f3": 500}, "b": {"f1": 2000, "f2": 4000, "f3": 1000}}
    # RLE and CSS scale with depth. TMM normalises composition, so an exact doubling is
    # the same composition and TMM deliberately returns equal factors: that difference is
    # the whole reason to offer more than one method.
    expected = {"rle": 2.0, "css": 2.0, "tmm": 1.0}
    for name, function in (("rle", rle), ("tmm", tmm), ("css", css)):
        factors, _ = function(base)
        ratio = factors["b"] / factors["a"]
        assert abs(ratio - expected[name]) < 0.01, (name, factors, ratio)
        print(name, "factor ratio", round(ratio, 4), "expected", expected[name])


def test_zero_handling_all():
    table = {"a": {"f1": 10, "f2": 0, "f3": 30}}
    for name, function in (("clr", clr), ("alr", alr), ("ilr", ilr)):
        values, step = function(table)
        assert all(math.isfinite(v) for v in values["a"].values()), (name, values)
        print(name, "handles zero ok", step.params.get("zero_handling"))


def test_prevalence_filter():
    table = {"a": {"f1": 10, "f2": 1}, "b": {"f1": 20, "f2": 0}}
    kept, step = prevalence_filter(table, min_count=8, min_samples=1)
    assert "f1" in kept["a"] and "f2" not in kept["a"], kept
    assert step.params["features_dropped"] == 1
    print("prevalence filter ok")


def test_bray_curtis_identity():
    table = {"a": {"f1": 1, "f2": 2}, "b": {"f1": 2, "f2": 4}}
    distances, _ = bray_curtis(table)
    # The same composition at different depth is identical, so distance is zero.
    assert abs(distances[0][1]) < 1e-12, distances
    print("bray-curtis depth invariance ok")


if __name__ == "__main__":
    test_tss()
    test_alr()
    test_ilr_two_parts()
    test_ilr_preserves_aitchison()
    test_size_factors_scale()
    test_zero_handling_all()
    test_prevalence_filter()
    test_bray_curtis_identity()
    print("all transform tests passed")
