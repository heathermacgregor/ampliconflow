"""Eigenvalue spectrum of a correlation matrix against the Marchenko-Pastur bulk.

A thresholded network is only as good as its threshold, and the bulk is what makes the
threshold defensible: eigenvalues inside the band are indistinguishable from noise. Two
checks travel with the numbers, because both have bitten this project: the matrix must be a
correlation matrix (trace equals the number of features), and a single dominant eigenvalue
means no threshold can be honest, since cutting above it discards the gradient and cutting
below it keeps the noise.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Spectrum:
    eigenvalues: np.ndarray
    lower: float
    upper: float
    signal: int
    trace: float
    dominant: float
    warning: str | None


def correlation_spectrum(clr: np.ndarray) -> Spectrum:
    """Eigenvalues of the feature correlation matrix, computed by SVD.

    The p x p correlation matrix is never formed: for the feature counts used here it would be
    tens of thousands squared. The non-zero eigenvalues equal the squared singular values of
    the standardised data over n, which is the same spectrum in a fraction of the memory.
    """
    matrix = np.asarray(clr, dtype=float)
    n, p = matrix.shape
    centred = matrix - matrix.mean(axis=0)
    scale = centred.std(axis=0)
    scale[scale == 0] = 1.0
    standardised = centred / scale
    singular = np.linalg.svd(standardised, compute_uv=False)
    eigenvalues = (singular ** 2) / n
    ratio = p / n
    lower = float((1 - np.sqrt(ratio)) ** 2)
    upper = float((1 + np.sqrt(ratio)) ** 2)
    dominant = float(eigenvalues.max()) if eigenvalues.size else 0.0
    warning = None
    if dominant > 3 * upper:
        warning = ("one eigenvalue dominates the bulk by more than threefold; a threshold "
                   "either discards that gradient or keeps the noise, so a thresholded "
                   "network would misrepresent the data")
    return Spectrum(eigenvalues=np.sort(eigenvalues)[::-1], lower=lower, upper=upper,
                    signal=int((eigenvalues > upper).sum()), trace=float(eigenvalues.sum()),
                    dominant=dominant, warning=warning)
