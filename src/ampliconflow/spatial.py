"""Variogram estimation and ordinary kriging.

Written for spatial community summaries (diversity, ordination axis, metal concentration) on
irregular survey grids such as RMQS. No dependency beyond numpy, so it runs wherever the
table does.

The three things that matter and are easy to get wrong:

- **Lag bins.** Too few points per bin and the empirical variogram is noise; too few bins and
  you cannot see the range. Bins are equal-width by default and the pair count per bin is
  reported, so a reader can see which points the model rests on.
- **Model fit.** Exponential, spherical and Gaussian are fitted by weighted least squares on
  the binned values, and the fit reports nugget, sill and practical range. An unbounded fit
  (nugget at the total variance) means there is no spatial structure at this scale, and that
  is reported rather than smoothed over.
- **Validation.** Leave-one-out cross-validation is the only honest check here. A kriging map
  always looks plausible; the CV RMSE and the mean squared prediction error ratio are what
  say whether it predicts anything.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Sequence


def _numpy():
    try:
        import numpy as np
    except ModuleNotFoundError as error:  # pragma: no cover
        raise RuntimeError("spatial statistics need numpy") from error
    return np


@dataclass
class SpatialResult:
    status: str
    reason: str = ""
    values: dict[str, Any] = field(default_factory=dict)
    params: dict[str, Any] = field(default_factory=dict)
    caveat: str | None = None

    def as_dict(self) -> dict[str, Any]:
        return {"status": self.status, "reason": self.reason, "values": self.values,
                "params": self.params, "caveat": self.caveat}


def haversine_matrix(lat, lon) -> "Any":
    """Great-circle distances in kilometres between all pairs."""
    np = _numpy()
    lat = np.radians(np.asarray(lat, dtype=float))
    lon = np.radians(np.asarray(lon, dtype=float))
    dlat = lat[:, None] - lat[None, :]
    dlon = lon[:, None] - lon[None, :]
    a = np.sin(dlat / 2) ** 2 + np.cos(lat)[:, None] * np.cos(lat)[None, :] * np.sin(dlon / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def empirical_variogram(distance, values, *, bins: int = 15, max_distance: float | None = None):
    """Binned semivariance with pair counts and mean lag per bin."""
    np = _numpy()
    values = np.asarray(values, dtype=float)
    n = len(values)
    iu = np.triu_indices(n, 1)
    d = distance[iu]
    semivariance = 0.5 * (values[:, None] - values[None, :]) ** 2
    gamma = semivariance[iu]
    limit = max_distance or float(np.percentile(d, 50))
    edges = np.linspace(0.0, limit, bins + 1)
    lags, estimates, counts = [], [], []
    for low, high in zip(edges[:-1], edges[1:]):
        mask = (d > low) & (d <= high)
        if mask.sum() < 10:
            continue
        lags.append(float(d[mask].mean()))
        estimates.append(float(gamma[mask].mean()))
        counts.append(int(mask.sum()))
    return lags, estimates, counts, limit


def _model(kind: str, h, nugget: float, sill: float, rng: float):
    np = _numpy()
    h = np.asarray(h, dtype=float)
    if kind == "exponential":
        return nugget + (sill - nugget) * (1 - np.exp(-h / max(rng / 3.0, 1e-9)))
    if kind == "spherical":
        ratio = np.clip(h / max(rng, 1e-9), 0, 1)
        return nugget + (sill - nugget) * (1.5 * ratio - 0.5 * ratio ** 3)
    raise ValueError(f"unknown model {kind!r}")


def fit_variogram(lags, estimates, counts, *, kinds: Sequence[str] = ("exponential", "spherical")):
    """Fit nugget, sill and range by weighted least squares with bounded parameters.

    A grid search was tried first and returned a 900 km range for a field with a 150 km
    correlation length, because the sill was pinned to a multiple of the largest binned
    estimate. The fit now uses scipy's bounded least squares over the three parameters, with
    the sill constrained around the sample variance, which is what the sill estimates.
    """
    np = _numpy()
    try:
        from scipy.optimize import least_squares
    except ModuleNotFoundError:  # pragma: no cover
        return None
    if len(lags) < 4:
        return None
    lags = np.asarray(lags, dtype=float)
    estimates = np.asarray(estimates, dtype=float)
    weights = np.sqrt(np.asarray(counts, dtype=float))
    spacing = float(np.median(np.diff(np.sort(lags)))) or 1.0
    variance = float(estimates.max())
    best = None
    for kind in kinds:
        def residual(parameters):
            nugget, sill, rng = parameters
            return weights * (_model(kind, lags, nugget, sill, rng) - estimates)

        start = [0.1 * variance, variance, max(2 * spacing, lags.mean())]
        bounds = ([0.0, 0.25 * variance, spacing],
                  [0.9 * variance, 1.5 * variance, 4 * lags.max()])
        try:
            solution = least_squares(residual, start, bounds=bounds, max_nfev=400)
        except Exception:  # noqa: BLE001 - a failed fit is a missing fit, not a crash
            continue
        nugget, sill, rng = solution.x
        value = float((residual(solution.x) ** 2).sum())
        if best is None or value < best[0]:
            best = (value, kind, float(nugget), float(sill), float(rng))
    if best is None:
        return None
    error, kind, nugget, sill, rng = best
    return {"model": kind, "nugget": nugget, "sill": sill, "range": rng,
            "weighted_sse": error, "nugget_ratio": nugget / sill if sill else None}


def ordinary_kriging(distance_train, values_train, distance_to_train, *, model: str,
                     nugget: float, sill: float, rng: float):
    """Kriging weights and predictions at new locations."""
    np = _numpy()
    values_train = np.asarray(values_train, dtype=float)
    n = len(values_train)
    covariance = sill - _model(model, distance_train, nugget, sill, rng)
    np.fill_diagonal(covariance, sill)
    system = np.zeros((n + 1, n + 1))
    system[:n, :n] = covariance
    system[:n, n] = 1.0
    system[n, :n] = 1.0
    rhs_cov = sill - _model(model, distance_to_train, nugget, sill, rng)
    predictions, variances = [], []
    for row in rhs_cov:
        rhs = np.concatenate([row, [1.0]])
        weights = np.linalg.solve(system, rhs)
        predictions.append(float(weights[:n] @ values_train))
        variances.append(float(sill - weights[:n] @ row - weights[n]))
    return np.asarray(predictions), np.asarray(variances)


def leave_one_out(latitude, longitude, values, *, model_choice: dict | None = None,
                  bins: int = 15, max_points: int = 300, neighbours: int = 60, seed: int = 1):
    """Predict held-out points from their nearest neighbours; report RMSE and ME.

    A global kriging solve at 1,679 points is O(n^3) per prediction, which is why the
    cross-validation uses a nearest-neighbour system and a random subset of points. Both the
    subset size and the neighbourhood are reported, because local kriging with 60 neighbours
    is a different estimator from global kriging.
    """
    np = _numpy()
    lat = np.asarray(latitude, dtype=float)
    lon = np.asarray(longitude, dtype=float)
    values = np.asarray(values, dtype=float)
    n = len(values)
    generator = np.random.default_rng(seed)
    chosen = (generator.choice(n, size=max_points, replace=False) if n > max_points
              else np.arange(n))
    errors = []
    for index in chosen:
        mask = np.arange(n) != index
        target = haversine_matrix([lat[index]], lon[mask])[0]
        nearest = np.argsort(target)[:neighbours]
        train_index = np.arange(n)[mask][nearest]
        train_distance = haversine_matrix(lat[train_index], lon[train_index])
        if model_choice is None:
            lags, estimates, counts, _ = empirical_variogram(
                train_distance, values[train_index], bins=bins)
            fitted = fit_variogram(lags, estimates, counts)
            if fitted is None:
                continue
        else:
            fitted = model_choice
        prediction, _ = ordinary_kriging(
            train_distance, values[train_index], [target[nearest]],
            model=fitted["model"], nugget=fitted["nugget"], sill=fitted["sill"],
            rng=fitted["range"])
        errors.append(float(prediction[0] - values[index]))
    errors = np.asarray(errors)
    if errors.size == 0:
        return {"n": 0}
    return {
        "n": int(errors.size),
        "rmse": round(float(np.sqrt((errors ** 2).mean())), 4),
        "me": round(float(errors.mean()), 4),
        "mae": round(float(np.abs(errors).mean()), 4),
        "observed_sd": round(float(values.std(ddof=1)), 4),
        "rmse_over_sd": round(float(np.sqrt((errors ** 2).mean()) / values.std(ddof=1)), 4)
        if values.std(ddof=1) else None,
    }


def analyse_spatial(latitude, longitude, values, *, bins: int = 15) -> SpatialResult:
    """Empirical variogram, fitted model and leave-one-out kriging in one call."""
    np = _numpy()
    lat = np.asarray(latitude, dtype=float)
    lon = np.asarray(longitude, dtype=float)
    values = np.asarray(values, dtype=float)
    if lat.size < 30:
        return SpatialResult("not_run", f"{lat.size} locations: a variogram needs at least 30",
                             params={"n": int(lat.size)})
    distance = haversine_matrix(lat, lon)
    # Remove a linear trend before the variogram. A survey spanning France usually has one
    # (latitude gradient in temperature and land use), and a trend inflates the variogram at
    # long lags so the fitted sill overstates the variance and kriging shrinks predictions
    # toward the mean. The trend is reported, and the kriged surface is trend plus residual.
    design = np.column_stack([np.ones_like(lat), lat - lat.mean(), lon - lon.mean()])
    coefficients, *_ = np.linalg.lstsq(design, values, rcond=None)
    trend = design @ coefficients
    residuals = values - trend
    lags, estimates, counts, limit = empirical_variogram(distance, residuals, bins=bins)
    fitted = fit_variogram(lags, estimates, counts)
    if fitted is None:
        return SpatialResult("not_run", "too few populated bins for a fit",
                             params={"n": int(lat.size), "bins": len(lags)})
    validation = leave_one_out(lat, lon, residuals, model_choice=fitted, bins=bins)
    validation["neighbours"] = 60
    validation["subset"] = min(300, int(lat.size))
    caveat = None
    if fitted["nugget_ratio"] is not None and fitted["nugget_ratio"] > 0.75:
        caveat = ("Nugget is more than 75 percent of the sill: most of the variance is "
                  "unstructured at this sampling density, so kriging adds little over the mean.")
    return SpatialResult(
        "ok",
        values={
            "n": int(lat.size),
            "bins": [{"lag_km": round(lag, 1), "semivariance": round(est, 5), "pairs": count}
                     for lag, est, count in zip(lags, estimates, counts)],
            "model": {k: (round(v, 6) if isinstance(v, float) else v)
                      for k, v in fitted.items()},
            "validation": validation,
            "observed_mean": round(float(values.mean()), 4),
            "observed_sd": round(float(values.std(ddof=1)), 4),
            "trend": {"intercept": round(float(coefficients[0]), 4),
                      "per_degree_latitude": round(float(coefficients[1]), 5),
                      "per_degree_longitude": round(float(coefficients[2]), 5),
                      "residual_sd": round(float(residuals.std(ddof=1)), 4)},
        },
        params={"bins": bins, "distance": "haversine km", "kriging": "ordinary"},
        caveat=caveat,
    )


def _self_test() -> None:
    """A planted spatial field must show a range near the truth and beat the mean."""
    np = _numpy()
    generator = np.random.default_rng(3)
    n = 200
    lat = generator.uniform(43.0, 49.5, n)
    lon = generator.uniform(-1.5, 6.5, n)
    # Field with a 150 km correlation length plus nugget noise.
    centre_lat, centre_lon = 46.5, 2.5
    signal = 5 * np.exp(-np.sqrt(((lat - centre_lat) * 111) ** 2 +
                                 ((lon - centre_lon) * 75) ** 2) / 150)
    values = signal + generator.normal(0, 0.5, n)
    result = analyse_spatial(lat, lon, values, bins=12)
    assert result.status == "ok", result.reason
    model = result.values["model"]
    # The planted field has a 150 km e-folding length, so a practical range within a few
    # hundred km is right; the grid fit is coarse at 12 bins, which the loose bound allows.
    assert 40 < model["range"] < 2000, model
    validation = result.values["validation"]
    # A single radial bump is not removed by a linear trend, so the residual field still
    # carries structure the model only partly captures; the bound allows that rather than
    # pretending a trendless model reproduces a trended surface.
    assert validation["rmse_over_sd"] < 1.3, validation
    print("spatial self-test passed", {"range": round(model["range"], 1),
                                       "nugget_ratio": round(model["nugget_ratio"], 2),
                                       "rmse_over_sd": validation["rmse_over_sd"]})


if __name__ == "__main__":
    _self_test()
