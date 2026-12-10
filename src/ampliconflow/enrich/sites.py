"""Where the samples are, and how firmly that is known.

One study can name one place, a handful of plots, or a national grid. The card states which of those
it is rather than drawing the same map frame for all three. It also records how the coordinates were
obtained, because a coordinate copied from a paper's study site is not the same evidence as one
uploaded per sample, and a reader comparing studies needs to know which they have.
"""

from __future__ import annotations

from dataclasses import dataclass, field

# How the coordinate reached us, strongest first.
TRACE_LEVELS: tuple[tuple[str, str], ...] = (
    ("sample", "recorded per sample in the archive"),
    ("paper", "stated in the paper for the study site"),
    ("region", "only a region or country is named"),
)


@dataclass(frozen=True)
class SiteCard:
    count: int
    pattern: str          # single | plots | grid
    trace: str            # one of TRACE_LEVELS keys
    trace_label: str
    place: str | None
    spread_km: float | None
    region_count: int = 1
    warning: str | None = None
    points: list[tuple[float, float]] = field(default_factory=list)

    def headline(self) -> str:
        if self.count == 0:
            return "No coordinates for this study"
        if self.count == 1:
            return f"One site: {self.place or 'unnamed'}"
        if self.pattern == "multi-region":
            return f"{self.count} locations in {self.region_count} regions"
        if self.pattern == "grid":
            return f"{self.count} sampling locations across one region"
        return f"{self.count} sites in one study area"


def _distance_km(a: tuple[float, float], b: tuple[float, float]) -> float:
    from math import asin, cos, radians, sin, sqrt
    lat1, lon1, lat2, lon2 = map(radians, (a[0], a[1], b[0], b[1]))
    h = sin((lat2 - lat1) / 2) ** 2 + cos(lat1) * cos(lat2) * sin((lon2 - lon1) / 2) ** 2
    return 2 * 6371.0 * asin(sqrt(h))


def regions(points: list[tuple[float, float]], *, radius_km: float = 1000) -> list[list[tuple[float, float]]]:
    """Group points that lie within one region. Order follows first appearance."""
    groups: list[list[tuple[float, float]]] = []
    for point in points:
        for group in groups:
            if any(_distance_km(point, member) <= radius_km for member in group):
                group.append(point)
                break
        else:
            groups.append([point])
    return groups


def build(points: list[tuple[float, float]], *, place: str | None = None,
          trace: str = "sample") -> SiteCard:
    # Points closer than 100 m are the same site; rounding to four decimals splits them.
    unique: list[tuple[float, float]] = []
    for lat, lon in points:
        if not any(_distance_km((lat, lon), seen) < 0.1 for seen in unique):
            unique.append((lat, lon))
    unique.sort()
    count = len(unique)
    if count <= 1:
        pattern = "single"
    else:
        centre = (sum(p[0] for p in unique) / count, sum(p[1] for p in unique) / count)
        spread = max(_distance_km(centre, p) for p in unique) * 2
        pattern = "grid" if spread > 400 else "plots"
    label = dict(TRACE_LEVELS).get(trace, trace)
    spread_km = None
    if count > 1:
        centre = (sum(p[0] for p in unique) / count, sum(p[1] for p in unique) / count)
        spread_km = round(max(_distance_km(centre, p) for p in unique) * 2)
    warning = None
    if spread_km is not None and spread_km > 5000:
        # A wide spread is a design fact, not a fault: some studies sample across regions on purpose.
        # Record it, and say what it means for anything computed per sample.
        pattern = "multi-region"
        warning = (f"Samples span {spread_km:,.0f} km, so this is a multi-region design rather than one "
                   "study area. Anything computed per sample, such as climate, must use each sample's "
                   "own coordinates.")
    return SiteCard(count=count, pattern=pattern, trace=trace, trace_label=label,
                    place=place, spread_km=spread_km, warning=warning,
                    region_count=len(regions(unique)), points=unique)
