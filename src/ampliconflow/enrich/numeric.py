"""Continuous declared columns as distributions, not as a range in a sentence.

A range says where the ends are and nothing about the middle. A violin shows the middle, and the
statistics behind it (mean, median, range, sd, n) travel with the shape so a reader can check the
figure against the numbers.

Values that do not parse to a number are counted, never dropped silently: "Subtidal" beside "24 m" is
real metadata, and a violin of 32 depths out of 86 samples must say so.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

_NUM = re.compile(r"-?\d+(?:\.\d+)?")


@dataclass
class Series:
    name: str
    values: list[float]
    unparsed: list[str] = field(default_factory=list)

    @property
    def n(self) -> int:
        return len(self.values)

    @property
    def mean(self) -> float:
        return sum(self.values) / self.n

    @property
    def median(self) -> float:
        s = sorted(self.values)
        mid = len(s) // 2
        return s[mid] if len(s) % 2 else (s[mid - 1] + s[mid]) / 2

    @property
    def sd(self) -> float:
        m = self.mean
        return (sum((v - m) ** 2 for v in self.values) / (self.n - 1)) ** 0.5 if self.n > 1 else 0.0

    @property
    def low(self) -> float:
        return min(self.values)

    @property
    def high(self) -> float:
        return max(self.values)

    def summary(self) -> dict:
        return {"n": self.n, "mean": round(self.mean, 3), "median": round(self.median, 3),
                "sd": round(self.sd, 3), "low": round(self.low, 3), "high": round(self.high, 3),
                "unparsed": len(self.unparsed)}


def series(name: str, values: list) -> Series | None:
    """Parse one column. Returns None when fewer than five values are numeric."""
    nums: list[float] = []
    bad: list[str] = []
    for raw in values:
        if raw is None or raw == "":
            continue
        if isinstance(raw, (int, float)):
            nums.append(float(raw))
            continue
        text = str(raw)
        match = _NUM.search(text)
        # Only accept a number when the text is mostly that number, so "5-20cm" is not read as 5.
        is_range = re.search(r"\d\s*[-–]\s*\d", text) is not None
        if match and not is_range and len(re.sub(r"[^0-9.]", "", text)) <= len(match.group(0)) + 2:
            nums.append(float(match.group(0)))
        else:
            bad.append(text)
    if len(nums) < 5:
        return None
    return Series(name=name, values=nums, unparsed=bad)


def violin_path(s: Series, *, width: float = 120, height: float = 40, bins: int = 24) -> str:
    """An SVG path for a violin: mirrored density around a vertical axis, left to right horizontally.

    Density is a smoothed histogram. It is coarse on purpose: a KDE on 30 values implies more
    structure than the data holds.
    """
    if s.n < 5 or s.high == s.low:
        return ""
    span = s.high - s.low
    counts = [0] * bins
    for v in s.values:
        idx = min(bins - 1, int((v - s.low) / span * bins))
        counts[idx] += 1
    smooth = [sum(counts[max(0, i - 1):min(bins, i + 2)]) / 3 for i in range(bins)]
    peak = max(smooth) or 1
    half = width / 2 - 2
    up: list[str] = []
    down: list[str] = []
    for i, c in enumerate(smooth):
        x = (i + 0.5) / bins * width
        # A little floor keeps rare values visible rather than a needle.
        w = max(0.6, c / peak * half)
        up.append(f"{x:.1f},{height / 2 - w:.1f}")
        down.append(f"{x:.1f},{height / 2 + w:.1f}")
    return "M " + " L ".join(up + down[::-1]) + " Z"
