"""Longitudinal readiness, and the weighting that time-aligned models use."""

import pandas as pd

from ampliconflow.downstream.longitudinal import assess, time_decay_weights


def frame(subjects, points, step=1.0):
    rows = []
    for subject in subjects:
        for index in range(points):
            rows.append({"subject": subject, "time": index * step})
    return pd.DataFrame(rows)


def test_dense_regular_design_is_adequate():
    report = assess(frame(["a", "b", "c"], 12), "subject", "time")
    assert report.adequate_for_dynamics
    assert report.subjects == 3
    assert report.median_points == 12


def test_sparse_design_is_flagged_with_reasons():
    report = assess(frame(["a", "b", "c"], 3), "subject", "time")
    assert not report.adequate_for_dynamics
    assert any("time points" in reason for reason in report.reasons)


def test_too_few_subjects_cannot_separate_dynamics_from_noise():
    report = assess(frame(["a"], 12), "subject", "time")
    assert not report.adequate_for_dynamics
    assert any("subject" in reason for reason in report.reasons)


def test_irregular_spacing_is_reported():
    samples = pd.DataFrame({"subject": ["a"] * 8 + ["b"] * 8 + ["c"] * 8,
                            "time": [0, 1, 2, 3, 20, 21, 22, 23] * 3})
    report = assess(samples, "subject", "time")
    assert report.irregular
    assert any("intervals" in reason for reason in report.reasons)


def test_time_decay_halves_at_one_half_life():
    weights = time_decay_weights([0, 1, 2, None], anchor=0.0, half_life=1.0)
    assert abs(weights[0] - 1.0) < 1e-12
    assert abs(weights[1] - 0.5) < 1e-12
    assert abs(weights[2] - 0.25) < 1e-12
    assert weights[3] == 0.0     # an unknown time is not an average time
