"""Whether a study can support dynamical modelling at all, and time-weighted sampling.

Methods that fit dynamics — MDSINE2, Gaussian-process topic models, functional
zero-inflated Dirichlet-multinomial regression — need repeated observations of the same
subject at enough points to identify rates. Most amplicon studies cannot supply that: six
time points at irregular intervals on a handful of subjects will fit any model that is given
to them and will not distinguish between them.

This module answers the prior question before any of those methods is attempted, and provides
the time-decay weighting that time-aligned topic models use, so the answer is a number rather
than an opinion.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class LongitudinalReport:
    subjects: int
    points_per_subject: dict
    median_points: float
    median_spacing: float | None
    irregular: bool
    verdict: str
    reasons: list = field(default_factory=list)

    @property
    def adequate_for_dynamics(self) -> bool:
        return self.verdict.startswith("adequate")


def assess(samples, subject_column: str, time_column: str, *,
           minimum_points: int = 6, adequate_points: int = 10) -> LongitudinalReport:
    """Count the observations per subject and the spacing between them."""
    if subject_column not in samples.columns or time_column not in samples.columns:
        raise KeyError("subject and time columns are both required")
    subjects = {}
    for subject, moment in zip(samples[subject_column].tolist(),
                               samples[time_column].tolist()):
        try:
            value = float(moment)
        except (TypeError, ValueError):
            value = None
        subjects.setdefault(str(subject), []).append(value)

    points = {name: len([value for value in values if value is not None])
              for name, values in subjects.items()}
    spacings = []
    for values in subjects.values():
        numeric = sorted(value for value in values if value is not None)
        if len(numeric) >= 2:
            spacings.extend(np.diff(numeric).tolist())
    median_points = float(np.median(list(points.values()))) if points else 0.0
    median_spacing = float(np.median(spacings)) if spacings else None
    irregular = bool(spacings) and float(np.std(spacings) / max(np.mean(spacings), 1e-9)) > 0.5

    reasons = []
    if len(points) < 3:
        reasons.append(f"{len(points)} subject(s): dynamics cannot be separated from "
                       f"between-subject variation")
    if median_points < minimum_points:
        reasons.append(f"median {median_points:.0f} time points per subject; "
                       f"{minimum_points} needed for a rate to be identified")
    if irregular:
        reasons.append("sampling intervals vary by more than half their mean; methods that "
                       "assume regular spacing need the timestamps, not an index")
    verdict = "insufficient for dynamics"
    if median_points >= adequate_points and len(points) >= 3:
        verdict = "adequate for dynamics"
    elif median_points >= minimum_points and len(points) >= 3:
        verdict = "marginal for dynamics"
    return LongitudinalReport(subjects=len(points), points_per_subject=points,
                              median_points=median_points, median_spacing=median_spacing,
                              irregular=irregular, verdict=verdict, reasons=reasons)


def time_decay_weights(times, anchor: float, half_life: float) -> np.ndarray:
    """Exponential weights by distance from an anchor time, as time-aligned topic models use.

    Half the weight at one half-life, a quarter at two; samples with no timestamp get zero
    rather than the mean, because an unknown time is not an average time.
    """
    values = np.asarray([value if value is not None else np.nan for value in times], dtype=float)
    half_life = float(half_life) if half_life else 1.0
    weights = 0.5 ** (np.abs(values - anchor) / half_life)
    return np.nan_to_num(weights, nan=0.0)
