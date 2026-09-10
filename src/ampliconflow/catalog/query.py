"""Query/filter specification for ampflow find."""

from __future__ import annotations

from pydantic import BaseModel, Field


class GeoFilter(BaseModel):
    place: str | None = None  # country / place name
    near: tuple[float, float] | None = None  # (lat, lon)
    radius_km: float | None = None


class Query(BaseModel):
    target_gene: str | None = None
    region: str | None = None
    environment: str | None = None
    geo: GeoFilter = Field(default_factory=GeoFilter)
    geo_ok: list[str] = Field(default_factory=lambda: ["metadata", "publication"])
    years: tuple[int, int] | None = None
    platform: str | None = None
    min_samples_per_study: int | None = None


def parse(text: str) -> Query:  # pragma: no cover - P2
    """Parse a human query string into a Query."""
    raise NotImplementedError("query string parser lands in P2")
