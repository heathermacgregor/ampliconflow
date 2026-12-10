"""OU rates are recovered from simulated return, and sparse series are refused."""

import numpy as np

from ampliconflow.downstream.dynamics import fit_glv, fit_ou


def simulate_ou(theta=1.0, equilibrium=5.0, sigma=0.2, points=200, seed=3, dt=0.1):
    rng = np.random.default_rng(seed)
    values = [equilibrium]
    for _ in range(points - 1):
        drift = theta * (equilibrium - values[-1]) * dt
        values.append(values[-1] + drift + rng.normal(0, sigma * np.sqrt(dt)))
    return np.arange(points) * dt, np.asarray(values)


def test_ou_recovers_the_rate_and_half_life():
    times, series = simulate_ou(theta=1.0)
    fit = fit_ou(series, times)
    assert fit is not None
    assert 0.5 < fit.theta < 2.0
    assert abs(fit.half_life - np.log(2) / fit.theta) < 1e-9
    assert abs(fit.equilibrium - 5.0) < 1.0


def test_ou_refuses_too_few_points():
    times = np.array([0.0, 1.0, 2.0])
    assert fit_ou(np.array([1.0, 2.0, 3.0]), times) is None


def test_ou_reports_half_life_in_the_series_units():
    times, series = simulate_ou(theta=0.5)
    fit = fit_ou(series, times)
    assert fit is not None and fit.half_life > np.log(2) / 1.5


def test_glv_returns_a_square_interaction_matrix():
    rng = np.random.default_rng(7)
    times = np.arange(30) * 0.1
    base = rng.normal(0, 0.1, size=(30, 4)).cumsum(axis=0) + 3.0
    fit = fit_glv(base, times, ["a", "b", "c", "d"], ridge=0.5)
    assert fit is not None
    assert fit.interactions.shape == (4, 4)
    assert fit.points == 29
    assert fit.spectral_radius >= 0.0
