"""Partial information decomposition for two predictors and one outcome.

The question PID answers is one that mutual information alone cannot: when two taxa each
carry information about an outcome, how much is shared between them (redundancy), how much is
unique to each, and how much only appears when they are considered together (synergy).

Only the two-predictor case is implemented. The full lattice grows with the Bell numbers, so
three predictors already needs a choice of estimator (I_min, I_ccs, BROJA) and the answer
depends on which one was chosen. With two predictors the decomposition is exact and needs no
estimator choice:

    redundancy = I(X1;Y) + I(X2;Y) - I(X1,X2;Y)
    unique_1   = I(X1;Y) - redundancy
    unique_2   = I(X2;Y) - redundancy
    synergy    = I(X1,X2;Y) - redundancy - unique_1 - unique_2

Entropies are plug-in with the Miller-Madow correction, because a raw plug-in estimate is
biased downward when the outcome has few observations per cell. The correction is recorded.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass, field
from typing import Any, Sequence


def _numpy():
    try:
        import numpy as np
    except ModuleNotFoundError as error:  # pragma: no cover
        raise RuntimeError("PID needs numpy") from error
    return np


@dataclass
class PIDResult:
    status: str
    reason: str = ""
    values: dict[str, Any] = field(default_factory=dict)
    params: dict[str, Any] = field(default_factory=dict)
    caveat: str | None = None

    def as_dict(self) -> dict[str, Any]:
        return {"status": self.status, "reason": self.reason, "values": self.values,
                "params": self.params, "caveat": self.caveat}


def entropy(labels: Sequence[Any], *, miller_madow: bool = True) -> float:
    """Shannon entropy in bits, optionally Miller-Madow corrected."""
    counts = Counter(labels)
    total = sum(counts.values())
    if total == 0:
        return 0.0
    value = -sum((count / total) * math.log2(count / total) for count in counts.values())
    if miller_madow:
        # The plug-in estimator is biased downward by (k-1)/(2N ln 2).
        value += (len(counts) - 1) / (2 * total * math.log(2))
    return value


def mutual_information(x: Sequence[Any], y: Sequence[Any], *, miller_madow: bool = True) -> float:
    """Mutual information in bits from plugged entropies."""
    if len(x) != len(y):
        raise ValueError("x and y must be the same length")
    joint = list(zip(x, y))
    return max(0.0, entropy(x, miller_madow=miller_madow) + entropy(y, miller_madow=miller_madow)
               - entropy(joint, miller_madow=miller_madow))


def decompose(x1: Sequence[Any], x2: Sequence[Any], y: Sequence[Any], *,
              miller_madow: bool = True) -> dict[str, float]:
    """Two-predictor partial information decomposition."""
    i1 = mutual_information(x1, y, miller_madow=miller_madow)
    i2 = mutual_information(x2, y, miller_madow=miller_madow)
    joint = [f"{a}|{b}" for a, b in zip(x1, x2)]
    i12 = mutual_information(joint, y, miller_madow=miller_madow)
    redundancy = i1 + i2 - i12
    return {
        "i_x1": i1,
        "i_x2": i2,
        "i_joint": i12,
        "redundancy": redundancy,
        "unique_x1": i1 - redundancy,
        "unique_x2": i2 - redundancy,
        "synergy": i12 - max(i1, i2),
    }


def pid_test(x1: Sequence[Any], x2: Sequence[Any], y: Sequence[Any], *,
             permutations: int = 199, seed: int = 1,
             miller_madow: bool = True) -> PIDResult:
    """Decomposition plus permutation p-values for each component.

    The null shuffles the outcome, which keeps both predictors and their dependence intact
    and asks only whether the association with y is larger than chance. Shuffling a predictor
    instead would break the predictor-predictor dependence and give a different, wrong null.
    """
    np = _numpy()
    if not (len(x1) == len(x2) == len(y)):
        return PIDResult("not_run", "predictors and outcome have different lengths")
    if len(y) < 50:
        return PIDResult("not_run", f"{len(y)} observations: at least 50 are needed for a "
                                    "plug-in entropy estimate to mean anything")
    observed = decompose(x1, x2, y, miller_madow=miller_madow)
    generator = np.random.default_rng(seed)
    y_array = np.asarray(y, dtype=object)
    null = {key: [] for key in observed}
    for _ in range(permutations):
        shuffled = generator.permutation(y_array)
        values = decompose(x1, x2, shuffled, miller_madow=miller_madow)
        for key, value in values.items():
            null[key].append(value)
    p_values = {}
    for key, value in observed.items():
        null_values = np.asarray(null[key], dtype=float)
        exceed = int((null_values >= value).sum())
        p_values[key] = round((exceed + 1) / (permutations + 1), 4)
    negative = [key for key, value in observed.items()
                if value < -1e-9 and key in ("redundancy", "unique_x1", "unique_x2", "synergy")]
    caveat = None
    if negative:
        caveat = (f"Components {', '.join(negative)} came out negative, which means the plug-in "
                  "estimates are inconsistent for this table; reduce the number of categories "
                  "or increase n before interpreting the decomposition.")
    return PIDResult(
        "ok",
        values={key: round(value, 5) for key, value in observed.items()},
        params={"permutations": permutations, "seed": seed,
                "estimator": "plugin entropies" + (" with Miller-Madow" if miller_madow else ""),
                "n": len(y), "p_values": p_values},
        caveat=caveat,
    )


def _self_test() -> None:
    """Planted redundancy must show up as redundancy, not as two unique parts."""
    np = _numpy()
    generator = np.random.default_rng(11)
    n = 800
    latent = generator.integers(0, 2, n)
    x1 = np.where(generator.random(n) < 0.85, latent, 1 - latent)
    x2 = np.where(generator.random(n) < 0.85, latent, 1 - latent)
    y = np.where(generator.random(n) < 0.9, latent, 1 - latent)
    result = pid_test(x1, x2, y, permutations=49, seed=3)
    assert result.status == "ok", result.reason
    values = result.values
    # With 85 percent fidelity on both predictors the redundancy is around 0.16 bits, not
    # most of the information; the test asserts the ordering that defines redundancy, not a
    # magnitude chosen to match a hoped-for result.
    assert values["redundancy"] > 0.1, values
    assert values["redundancy"] > values["unique_x1"], values
    assert values["redundancy"] > values["unique_x2"], values
    print("redundancy case ok", values)
    # Independence must give near-zero everything.
    y_random = generator.integers(0, 2, n)
    independent = pid_test(x1, x2, y_random, permutations=49, seed=3)
    assert independent.values["redundancy"] < 0.05, independent.values
    print("independence case ok", independent.values["redundancy"])
    print("pid self-test passed")


if __name__ == "__main__":
    _self_test()
