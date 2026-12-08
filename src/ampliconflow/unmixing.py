"""Spectral unmixing with unknown endmembers.

Given samples that are mixtures of a few sources, the question is what the sources are and in
what proportion each sample contains them. Non-negative matrix factorisation answers it:

    X ≈ W H,  X (samples x features) >= 0,  W (samples x k) >= 0,  H (k x features) >= 0

with rows of H the endmember profiles and rows of W the mixing weights.

The honest limitation is identifiability. NMF recovers the true endmembers only when the data
contains nearly pure samples of each source — the pure-pixel assumption. Without that, the
factors are an arbitrary non-negative basis and naming them after their top taxon is
storytelling. The module therefore reports, for each endmember, the maximum weight observed
across samples: a maximum near 1 means a pure sample exists and the factor is likely real; a
maximum near 0.4 means no sample is dominated by that source and the factor is a
decomposition, not a discovered endmember.

Solutions are not unique, so several random starts are run and the best reconstruction is
kept, with the spread in reconstruction error reported. A single start hides how unstable the
factorisation is.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence


def _numpy():
    try:
        import numpy as np
    except ModuleNotFoundError as error:  # pragma: no cover
        raise RuntimeError("unmixing needs numpy") from error
    return np


@dataclass
class UnmixResult:
    status: str
    reason: str = ""
    values: dict[str, Any] = field(default_factory=dict)
    params: dict[str, Any] = field(default_factory=dict)
    caveat: str | None = None

    def as_dict(self) -> dict[str, Any]:
        return {"status": self.status, "reason": self.reason, "values": self.values,
                "params": self.params, "caveat": self.caveat}


def _proportions(counts: Mapping[str, Mapping[str, int]]):
    np = _numpy()
    samples = list(counts)
    features = sorted({feature for row in counts.values() for feature in row})
    matrix = np.asarray([[float(counts[sample].get(feature, 0)) for feature in features]
                         for sample in samples])
    totals = matrix.sum(axis=1, keepdims=True)
    totals[totals == 0] = 1.0
    return matrix / totals, samples, features


def _nmf(X, k: int, *, iterations: int = 400, seed: int = 0):
    """Frobenius-norm NMF by multiplicative updates (Lee and Seung)."""
    np = _numpy()
    generator = np.random.default_rng(seed)
    scale = math.sqrt(max(X.mean(), 1e-9) / max(k, 1))
    W = generator.random((X.shape[0], k)) * scale + 1e-9
    H = generator.random((k, X.shape[1])) * scale + 1e-9
    for _ in range(iterations):
        H *= (W.T @ X) / (W.T @ W @ H + 1e-12)
        W *= (X @ H.T) / (W @ H @ H.T + 1e-12)
    error = float(((X - W @ H) ** 2).sum())
    return W, H, error


def unmix(counts: Mapping[str, Mapping[str, int]], *, components: int = 3, restarts: int = 5,
          seed: int = 1, top: int = 10) -> UnmixResult:
    """Endmember profiles, mixing weights, purity and a reconstruction error per restart."""
    np = _numpy()
    X, samples, features = _proportions(counts)
    if X.shape[0] < 20:
        return UnmixResult("not_run", f"{X.shape[0]} samples: unmixing needs at least 20",
                           params={"samples": X.shape[0]})
    if X.shape[1] < components:
        return UnmixResult("not_run", "fewer features than components")
    best = None
    errors = []
    for attempt in range(restarts):
        W, H, error = _nmf(X, components, seed=seed + attempt)
        errors.append(error)
        if best is None or error < best[2]:
            best = (W, H, error)
    W, H, error = best
    # Normalise each endmember profile to sum 1 and rescale weights so rows sum to 1.
    row_sums = H.sum(axis=1, keepdims=True)
    row_sums[row_sums == 0] = 1.0
    H = H / row_sums
    weight_sums = W.sum(axis=1, keepdims=True)
    weight_sums[weight_sums == 0] = 1.0
    weights = W / weight_sums

    endmembers = []
    for index in range(components):
        order = np.argsort(H[index])[::-1][:top]
        endmembers.append({
            "endmember": index,
            "top_features": [{"feature": features[i], "share": round(float(H[index][i]), 4)}
                             for i in order if H[index][i] > 0],
            "max_weight": round(float(weights[:, index].max()), 4),
            "max_weight_sample": samples[int(np.argmax(weights[:, index]))],
            "mean_weight": round(float(weights[:, index].mean()), 4),
        })
    purities = [item["max_weight"] for item in endmembers]
    caveat = None
    if max(purities) < 0.8:
        caveat = ("No endmember reaches a weight above 0.8 in any sample: the pure-pixel "
                  "assumption fails, so these factors are a non-negative basis of the data, "
                  "not identified sources. Do not name them after their top taxa.")
    return UnmixResult(
        "ok",
        values={
            "samples": int(X.shape[0]),
            "features": int(X.shape[1]),
            "components": components,
            "reconstruction_error": round(error, 6),
            "error_spread": [round(min(errors), 6), round(max(errors), 6)],
            "endmembers": endmembers,
            "purity": purities,
            "weights": [[round(float(value), 4) for value in row] for row in weights],
            "sample_names": samples,
        },
        params={"components": components, "restarts": restarts, "seed": seed,
                "algorithm": "nmf, frobenius, multiplicative updates"},
        caveat=caveat,
    )


def _self_test() -> None:
    """Two planted sources must be recovered when pure samples exist."""
    np = _numpy()
    generator = np.random.default_rng(4)
    features = 60
    source_a = generator.dirichlet(np.ones(features) * 0.5)
    source_b = generator.dirichlet(np.ones(features) * 0.5)
    counts = {}
    for i in range(200):
        # Half the samples are nearly pure, which is the condition for identifiability.
        weight = 0.02 if i < 100 else 0.98
        mixture = weight * source_a + (1 - weight) * source_b
        counts[f"s{i}"] = {f"f{j}": int(round(value * 5000))
                           for j, value in enumerate(mixture)}
    result = unmix(counts, components=2, restarts=3, seed=2)
    assert result.status == "ok", result.reason
    purity = max(result.values["purity"])
    assert purity > 0.8, result.values["purity"]
    assert result.caveat is None, result.caveat
    print("pure-sample case ok", result.values["purity"], result.values["reconstruction_error"])

    # Well mixed samples with no pure end: the caveat must fire.
    mixed = {}
    for i in range(200):
        weight = 0.4 + 0.2 * (i % 3) / 2
        mixture = weight * source_a + (1 - weight) * source_b
        mixed[f"s{i}"] = {f"f{j}": int(round(value * 5000))
                          for j, value in enumerate(mixture)}
    weak = unmix(mixed, components=2, restarts=3, seed=2)
    assert weak.caveat is not None, weak.values["purity"]
    print("no-pure-sample case ok", weak.values["purity"])
    print("unmixing self-test passed")


if __name__ == "__main__":
    _self_test()
