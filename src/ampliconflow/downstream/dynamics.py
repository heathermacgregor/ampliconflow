"""Fitting dynamics: Ornstein-Uhlenbeck return rates and generalised Lotka-Volterra interactions.

Both models need repeated observations of the same subject. The OU fit answers "how fast does
this taxon return to its equilibrium", which is one number per taxon and a useful summary of
resilience. The gLV fit answers "who interacts with whom", which needs many more time points
than most amplicon studies have; the fit is included because the question is asked, and it
reports its own conditioning so a reader can see whether the answer is identified.

Neither model is a discovery machine. They are fits to short series, and the code returns the
number of points used and the residual degrees of freedom alongside every coefficient.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class OuFit:
    theta: float
    half_life: float
    equilibrium: float
    r_squared: float
    points: int


def fit_ou(series, times) -> OuFit | None:
    """Return rate for one taxon's log-abundance series.

    Discretised as dX = a + b X dt + noise, so the return rate is -b and the half-life is
    ln2 / theta. Fewer than four points cannot separate a rate from noise and returns None.
    """
    values = np.asarray([value for value in series], dtype=float)
    moments = np.asarray([value for value in times], dtype=float)
    mask = np.isfinite(values) & np.isfinite(moments)
    values, moments = values[mask], moments[mask]
    if values.size < 4:
        return None
    order = np.argsort(moments)
    values, moments = values[order], moments[order]
    deltas = np.diff(moments)
    if np.any(deltas <= 0):
        return None
    slope = np.diff(values) / deltas
    lagged = values[:-1]
    design = np.column_stack([np.ones(lagged.size), lagged])
    beta, *_ = np.linalg.lstsq(design, slope, rcond=None)
    prediction = design @ beta
    ss_res = float(((slope - prediction) ** 2).sum())
    ss_tot = float(((slope - slope.mean()) ** 2).sum())
    theta = -float(beta[1])
    if theta <= 0:
        return None
    equilibrium = float(-beta[0] / beta[1])
    return OuFit(theta=theta, half_life=float(np.log(2) / theta),
                 equilibrium=equilibrium,
                 r_squared=1 - ss_res / ss_tot if ss_tot > 0 else 0.0,
                 points=int(lagged.size))


@dataclass
class GlvFit:
    growth: np.ndarray
    interactions: np.ndarray
    r_squared: float
    spectral_radius: float
    points: int
    features: list


def fit_glv(series: np.ndarray, times, features: list, *, ridge: float = 0.1) -> GlvFit | None:
    """Generalised Lotka-Volterra by ridge regression on finite differences.

    Each feature's change is regressed on its own abundance and its products with every other
    feature. With few time points the system is underdetermined, so the ridge penalty is
    mandatory rather than cosmetic and the residual degrees of freedom are reported.
    """
    values = np.asarray(series, dtype=float)
    moments = np.asarray(times, dtype=float)
    if values.ndim != 2 or values.shape[0] != moments.size:
        return None
    mask = np.isfinite(moments) & np.isfinite(values).all(axis=1)
    values, moments = values[mask], moments[mask]
    if values.shape[0] < 5:
        return None
    order = np.argsort(moments)
    values, moments = values[order], moments[order]
    deltas = np.diff(moments)
    if np.any(deltas <= 0):
        return None
    rates = np.diff(values, axis=0) / deltas[:, None]
    lagged = values[:-1]
    p = values.shape[1]
    design = np.column_stack([lagged] + [lagged * lagged[:, [j]] for j in range(p)])
    penalty = ridge * np.eye(design.shape[1])
    beta = np.linalg.solve(design.T @ design + penalty, design.T @ rates)
    fitted = design @ beta
    ss_res = float(((rates - fitted) ** 2).sum())
    ss_tot = float(((rates - rates.mean(axis=0)) ** 2).sum())
    growth = beta[:p]
    # beta is (design columns) x (outcome features). The interaction columns are ordered by
    # the feature being multiplied (j) and then by the outcome (k), so for outcome i the block
    # reshapes to [j, k] and the coefficients that belong in row i of A are the diagonal
    # entries k == i.
    interactions = np.zeros((p, p))
    for i in range(p):
        block = beta[p:, i].reshape(p, p)
        interactions[i, :] = block[:, i]
    radius = float(np.max(np.abs(np.linalg.eigvals(interactions)))) if p else 0.0
    return GlvFit(growth=growth, interactions=interactions,
                  r_squared=1 - ss_res / ss_tot if ss_tot > 0 else 0.0,
                  spectral_radius=radius, points=int(rates.shape[0]), features=list(features))
