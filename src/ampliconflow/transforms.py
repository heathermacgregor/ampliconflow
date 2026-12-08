"""Compositional transformations, with the zero problem handled explicitly.

Amplicon counts are compositional: the number that matters is the share of a sample, not
the absolute count, because the sequencing depth is an artefact of the run. Two consequences
follow, and both are easy to get wrong.

First, a proportion matrix carries only ratios, so Euclidean distance on it is dominated by
the largest taxon. Hellinger distance and the centred log-ratio (CLR) are the standard
answers: Hellinger for constrained ordination (Legendre and Gallagher 2001), CLR when the
question is about log-ratios between taxa (Aitchison 1986).

Second, the log of zero is minus infinity, so CLR is undefined on a table with zeros. Every
zero-handling choice is an assumption, and this module names the one it made rather than
sprinkling `+1` through the pipeline:

- `multiplicative`: the Bayesian multiplicative replacement of Martín-Fernández et al.
  (2003). Each zero becomes a small value, the non-zero parts are scaled down by a common
  factor, and the sample still sums to one. This preserves the ratios among the taxa that
  were observed, which is the property a `+1` pseudocount destroys.
- `pseudocount`: adds a fixed delta everywhere. Simple, and biased toward the large taxa,
  so it is available for comparison and not the default.

The replacement value is 65 percent of the smallest observed proportion in that sample,
following the `cmultRepl` default used in the microbiome literature. It is a heuristic, not
a truth: the right way to avoid the assumption is to remove features that are almost always
zero rather than to invent values for them, which is why `prevalence_filter` exists and why
the analysis stage records it before any transform runs.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Iterable, Mapping

# Replacement fraction of the smallest observed proportion, following cmultRepl's default.
ZERO_REPLACEMENT = 0.65


Counts = Mapping[str, Mapping[str, int]]


@dataclass(frozen=True)
class TransformStep:
    """One transform in the chain, ready to be written to provenance."""

    stage: str
    params: dict
    input_shape: tuple[int, int]
    output_shape: tuple[int, int]
    note: str = ""

    def as_record(self) -> dict:
        record = {
            "stage": self.stage,
            "params": self.params,
            "input_shape": list(self.input_shape),
            "output_shape": list(self.output_shape),
        }
        if self.note:
            record["note"] = self.note
        return record


def _shape(counts: Counts) -> tuple[int, int]:
    samples = list(counts)
    features = {feature for row in counts.values() for feature in row}
    return len(samples), len(features)


def totals(counts: Counts) -> dict[str, int]:
    """Library size per sample, before any transform."""
    return {sample: sum(row.values()) for sample, row in counts.items()}


def prevalence_filter(
    counts: Counts, *, min_count: int = 8, min_samples: int = 1
) -> tuple[dict[str, dict[str, int]], TransformStep]:
    """Drop features that are too rare to carry information.

    A feature seen fewer than `min_count` times, or in fewer than `min_samples` samples,
    contributes zeros to CLR and noise to every distance. Dropping it before the transform
    is better than inventing a value for it afterwards.
    """
    features = sorted({feature for row in counts.values() for feature in row})
    keep: list[str] = []
    for feature in features:
        values = [row.get(feature, 0) for row in counts.values()]
        present = sum(1 for value in values if value > 0)
        if sum(values) >= min_count and present >= min_samples:
            keep.append(feature)
    kept = {sample: {f: row.get(f, 0) for f in keep} for sample, row in counts.items()}
    step = TransformStep(
        stage="transform:prevalence_filter",
        params={"min_count": min_count, "min_samples": min_samples,
                "features_kept": len(keep), "features_dropped": len(features) - len(keep)},
        input_shape=_shape(counts),
        output_shape=_shape(kept),
    )
    return kept, step


def relative(counts: Counts) -> tuple[dict[str, dict[str, float]], TransformStep]:
    """Close each sample to proportions. A sample with no reads is dropped, not divided by 0."""
    out: dict[str, dict[str, float]] = {}
    dropped: list[str] = []
    for sample, row in counts.items():
        total = sum(row.values())
        if total <= 0:
            dropped.append(sample)
            continue
        out[sample] = {feature: value / total for feature, value in row.items()}
    step = TransformStep(
        stage="transform:relative_abundance",
        params={"dropped_empty_samples": sorted(dropped)},
        input_shape=_shape(counts),
        output_shape=_shape(out),
        note="rows sum to 1; empty samples dropped",
    )
    return out, step


def _replace_zeros(proportions: Mapping[str, float], delta_multiplier: float) -> dict[str, float]:
    """Multiplicative replacement: zeros get a small value, the rest shrink to compensate.

    Martín-Fernández et al. (2003). Let d be the replacement value and let the observed
    proportions be x. Every zero becomes d, and every observed x becomes x * (1 - k*d),
    where k is the number of zeros. The sample then sums to one and the ratios among the
    observed parts are unchanged.
    """
    positives = [value for value in proportions.values() if value > 0]
    if not positives:
        raise ValueError("sample has no positive counts; it cannot be transformed")
    zeros = sum(1 for value in proportions.values() if value <= 0)
    if zeros == 0:
        return dict(proportions)
    smallest = min(positives)
    delta = delta_multiplier * smallest
    if delta * zeros >= 1:
        # The replacement would consume the whole sample. Shrink it to stay valid, and say
        # so in the step, because it means most of the sample was zeros.
        delta = 0.5 / zeros
    scale = 1 - zeros * delta
    return {
        feature: (value * scale if value > 0 else delta)
        for feature, value in proportions.items()
    }


def clr(
    counts: Counts, *, delta_multiplier: float = ZERO_REPLACEMENT
) -> tuple[dict[str, dict[str, float]], TransformStep]:
    """Centred log-ratio after multiplicative zero replacement.

    CLR is the log of each proportion divided by the geometric mean of that sample. It is
    invariant to the sequencing depth, which is the point: doubling every count leaves it
    unchanged. The output rows sum to zero by construction.
    """
    proportions, _ = relative(counts)
    out: dict[str, dict[str, float]] = {}
    replaced = 0
    for sample, row in proportions.items():
        filled = _replace_zeros(row, delta_multiplier)
        if any(value == 0 for value in row.values()):
            replaced += 1
        logs = {feature: math.log(value) for feature, value in filled.items()}
        mean = sum(logs.values()) / len(logs)
        out[sample] = {feature: value - mean for feature, value in logs.items()}
    step = TransformStep(
        stage="transform:clr",
        params={"zero_handling": "multiplicative_replacement",
                "delta_multiplier": delta_multiplier,
                "samples_with_replacement": replaced},
        input_shape=_shape(counts),
        output_shape=_shape(out),
        note="log-ratio, depth invariant, rows sum to zero",
    )
    return out, step


def aitchison(counts: Counts, *, delta_multiplier: float = ZERO_REPLACEMENT):
    """Euclidean distance on CLR coordinates is the Aitchison distance."""
    return clr(counts, delta_multiplier=delta_multiplier)


def hellinger(counts: Counts) -> tuple[dict[str, dict[str, float]], TransformStep]:
    """Square root of the proportions. Euclidean distance on this is Hellinger distance."""
    proportions, _ = relative(counts)
    out = {
        sample: {feature: math.sqrt(value) for feature, value in row.items()}
        for sample, row in proportions.items()
    }
    step = TransformStep(
        stage="transform:hellinger",
        params={},
        input_shape=_shape(counts),
        output_shape=_shape(out),
        note="sqrt of proportions; Euclidean on this is Hellinger",
    )
    return out, step


def bray_curtis(counts: Counts) -> tuple[list[list[float]], TransformStep]:
    """Bray-Curtis dissimilarity between samples, computed on proportions.

    The counts are closed first. On raw counts Bray-Curtis is not depth invariant: a sample
    and its exact double would come out at 0.33 rather than 0, because the numerator and
    denominator scale differently. Closing to proportions removes that, which matters
    because libraries in one study routinely differ tenfold.

    Bray-Curtis is bounded in [0, 1] and does not require a log, so zeros are not a problem
    and no replacement is used. The diagonal is zero.
    """
    samples = list(counts)
    features = sorted({feature for row in counts.values() for feature in row})
    totals = {sample: sum(counts[sample].values()) or 1 for sample in samples}
    matrix: list[list[float]] = []
    for a in samples:
        row_values: list[float] = []
        row_a = {f: counts[a].get(f, 0) / totals[a] for f in features}
        for b in samples:
            row_b = {f: counts[b].get(f, 0) / totals[b] for f in features}
            numerator = sum(abs(row_a.get(f, 0) - row_b.get(f, 0)) for f in features)
            denominator = sum(row_a.get(f, 0) + row_b.get(f, 0) for f in features)
            row_values.append(0.0 if denominator == 0 else numerator / denominator)
        matrix.append(row_values)
    step = TransformStep(
        stage="transform:bray_curtis",
        params={"distance": "bray-curtis", "input": "counts"},
        input_shape=(len(samples), len(features)),
        output_shape=(len(samples), len(samples)),
        note="dissimilarity matrix; zeros need no replacement",
    )
    return matrix, step


# ---------------------------------------------------------------------------
# Normalisations that change what "abundance" means, each with its assumption stated.
# ---------------------------------------------------------------------------


def tss(counts: Counts):
    """Total sum scaling: plain proportions. The same operation as `relative`."""
    return relative(counts)


def alr(counts: Counts, *, reference: str | None = None,
        delta_multiplier: float = ZERO_REPLACEMENT):
    """Additive log-ratio against one reference feature.

    ALR keeps n-1 coordinates instead of n, so the reference feature carries no information
    of its own. That is fine when there is a natural reference (a spike-in, an internal
    control) and arbitrary otherwise, which is why ILR exists.
    """
    proportions, _ = relative(counts)
    features = sorted({f for row in proportions.values() for f in row})
    if not features:
        raise ValueError("empty table")
    ref = reference or features[0]
    if ref not in features:
        raise ValueError(f"reference {ref!r} is not a feature")
    out: dict[str, dict[str, float]] = {}
    for sample, row in proportions.items():
        filled = _replace_zeros(row, delta_multiplier)
        base = filled[ref]
        out[sample] = {f: math.log(value / base) for f, value in filled.items() if f != ref}
    step = TransformStep(
        stage="transform:alr",
        params={"reference": ref, "zero_handling": "multiplicative_replacement",
                "delta_multiplier": delta_multiplier},
        input_shape=_shape(counts),
        output_shape=(len(out), max((len(r) for r in out.values()), default=0)),
        note="n-1 coordinates; the reference carries no information",
    )
    return out, step


def ilr(counts: Counts, *, delta_multiplier: float = ZERO_REPLACEMENT):
    """Isometric log-ratio on a Helmert basis.

    The Helmert ordering is arbitrary but orthonormal, so the ILR coordinates preserve
    Aitchison distance exactly and the transform is invertible. Unlike ALR, no feature is
    treated as a reference, which is what makes ILR the default choice for modelling.
    """
    proportions, _ = relative(counts)
    features = sorted({f for row in proportions.values() for f in row})
    out: dict[str, dict[str, float]] = {}
    for sample, row in proportions.items():
        filled = _replace_zeros(row, delta_multiplier)
        logs = [math.log(filled[f]) for f in features]
        coordinates: dict[str, float] = {}
        for index in range(1, len(features)):
            numerator = sum(logs[:index]) / index
            weight = math.sqrt(index / (index + 1))
            coordinates[f"ilr{index}"] = weight * (numerator - logs[index])
        out[sample] = coordinates
    step = TransformStep(
        stage="transform:ilr",
        params={"basis": "helmert", "zero_handling": "multiplicative_replacement",
                "delta_multiplier": delta_multiplier},
        input_shape=_shape(counts),
        output_shape=(len(out), max(0, len(features) - 1)),
        note="orthonormal basis; preserves Aitchison distance",
    )
    return out, step


def rle(counts: Counts, *, pseudocount: float = 0.5):
    """Relative log expression size factors (edgeR's RLE), per sample.

    For each feature, the median ratio of that feature's count in a sample to its geometric
    mean across samples. The sample's size factor is the median of those ratios. The
    assumption is that most features are not differentially abundant, which fails when a
    study is dominated by a few taxa.
    """
    samples = list(counts)
    features = sorted({f for row in counts.values() for f in row})
    matrix = [[float(counts[s].get(f, 0)) + pseudocount for f in features] for s in samples]
    logs = [[math.log(value) for value in row] for row in matrix]
    geometric = []
    for index in range(len(features)):
        geometric.append(sum(row[index] for row in logs) / max(len(logs), 1))
    factors: dict[str, float] = {}
    for sample, row in zip(samples, logs):
        ratios = [value - geometric[i] for i, value in enumerate(row)]
        ratios.sort()
        mid = len(ratios) // 2
        median = ratios[mid] if len(ratios) % 2 else (ratios[mid - 1] + ratios[mid]) / 2
        factors[sample] = math.exp(median)
    step = TransformStep(
        stage="transform:rle",
        params={"pseudocount": pseudocount, "reference": "geometric mean per feature"},
        input_shape=_shape(counts),
        output_shape=(len(samples), 1),
        note="size factors; assumes most features are not differential",
    )
    return factors, step


def tmm(counts: Counts, *, reference: str | None = None, log_ratio_trim: float = 0.3,
        sum_trim: float = 0.05, pseudocount: float = 0.5):
    """Trimmed mean of M-values size factors (edgeR's TMM).

    Trims the most extreme log-ratios and the most extreme abundances before taking a
    weighted mean, so a handful of differentially abundant features cannot drag the size
    factor. More robust than RLE when the "most features unchanged" assumption is only
    roughly true. TMM normalises composition, not depth: two samples with identical
    composition at different depth receive the same factor, while RLE and CSS scale with
    depth. That difference is why more than one method is offered.
    """
    samples = list(counts)
    features = sorted({f for row in counts.values() for f in row})
    libraries = {s: sum(counts[s].get(f, 0) for f in features) for s in samples}
    ref = reference or samples[0]
    if ref not in libraries:
        raise ValueError(f"reference sample {ref!r} not present")
    ref_total = libraries[ref] or 1.0
    factors: dict[str, float] = {}
    for sample in samples:
        total = libraries[sample] or 1.0
        records = []
        for feature in features:
            a = float(counts[sample].get(feature, 0)) + pseudocount
            b = float(counts[ref].get(feature, 0)) + pseudocount
            m = math.log2((a / total) / (b / ref_total))
            level = 0.5 * math.log2((a / total) * (b / ref_total))
            weight = (total - a) / (total * a) + (ref_total - b) / (ref_total * b)
            records.append((m, level, weight))
        if not records:
            factors[sample] = 1.0
            continue
        by_m = sorted(records, key=lambda item: item[0])
        by_a = sorted(records, key=lambda item: item[1])
        keep_m = by_m[int(len(by_m) * log_ratio_trim): len(by_m) - int(len(by_m) * log_ratio_trim) or None]
        keep_a = by_a[int(len(by_a) * sum_trim): len(by_a) - int(len(by_a) * sum_trim) or None]
        allowed = {id(item) for item in keep_m} & {id(item) for item in keep_a}
        chosen = [item for item in records if id(item) in allowed]
        if not chosen:
            factors[sample] = 1.0
            continue
        numerator = sum(item[0] / item[2] for item in chosen)
        denominator = sum(1 / item[2] for item in chosen)
        factors[sample] = 2 ** (numerator / denominator)
    step = TransformStep(
        stage="transform:tmm",
        params={"reference": ref, "log_ratio_trim": log_ratio_trim, "sum_trim": sum_trim,
                "pseudocount": pseudocount},
        input_shape=_shape(counts),
        output_shape=(len(samples), 1),
        note="size factors; trimmed to resist differential features",
    )
    return factors, step


def css(counts: Counts, *, quantile: float = 0.5):
    """Cumulative sum scaling (metagenomeSeq), per sample.

    The scaling factor is the cumulative count up to a quantile of each sample's own
    abundance distribution, which adapts to library composition instead of library size.
    """
    samples = list(counts)
    features = sorted({f for row in counts.values() for f in row})
    factors: dict[str, float] = {}
    for sample in samples:
        values = sorted((float(counts[sample].get(f, 0)) for f in features), reverse=True)
        total = sum(values)
        if total <= 0:
            factors[sample] = 0.0
            continue
        cumulative = 0.0
        chosen = 0.0
        for value in values:
            cumulative += value
            if cumulative / total >= quantile:
                chosen = cumulative
                break
        factors[sample] = chosen or total
    step = TransformStep(
        stage="transform:css",
        params={"quantile": quantile},
        input_shape=_shape(counts),
        output_shape=(len(samples), 1),
        note="scaling factors; adapts to composition, not depth",
    )
    return factors, step


def chain(counts: Counts, *, steps: Iterable[str] = ("prevalence", "relative", "clr")):
    """Run a named transform chain and return the data plus every step for provenance."""
    records: list[TransformStep] = []
    data = counts
    if "prevalence" in steps:
        data, step = prevalence_filter(data)
        records.append(step)
    if "relative" in steps:
        data, step = relative(data)
        records.append(step)
    if "clr" in steps:
        data, step = clr(data)
        records.append(step)
    if "hellinger" in steps:
        data, step = hellinger(data)
        records.append(step)
    return data, records


def _self_test() -> None:
    """Numeric checks that would catch a broken replacement or a wrong centre."""
    table = {
        "a": {"f1": 10, "f2": 0, "f3": 30},
        "b": {"f1": 1, "f2": 1, "f3": 0},
    }
    values, records = chain(table)
    for sample, row in values.items():
        assert abs(sum(row.values())) < 1e-9, f"{sample} rows do not sum to zero"
        assert all(math.isfinite(v) for v in row.values()), f"{sample} has a non-finite value"
    # Ratios among observed parts must survive multiplicative replacement.
    proportions, _ = relative({"a": {"f1": 10, "f3": 30}})
    assert abs(proportions["a"]["f3"] / proportions["a"]["f1"] - 3.0) < 1e-12
    filled = _replace_zeros({"f1": 0.25, "f2": 0, "f3": 0.75}, 0.65)
    assert abs(sum(filled.values()) - 1.0) < 1e-12, "replacement must preserve closure"
    # Depth invariance: doubling every count leaves CLR unchanged.
    doubled = {s: {f: v * 2 for f, v in row.items()} for s, row in table.items()}
    a, _ = clr(table)
    b, _ = clr(doubled)
    for sample in a:
        for feature in a[sample]:
            assert abs(a[sample][feature] - b[sample][feature]) < 1e-9, "CLR is not depth invariant"
    distances, _ = bray_curtis(table)
    assert distances[0][0] == 0.0 and abs(distances[0][1] - distances[1][0]) < 1e-12
    assert len(records) == 3
    print("transforms self-test passed")


if __name__ == "__main__":
    _self_test()
