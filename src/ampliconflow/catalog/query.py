"""Query/filter specification for `ampflow find` (P2).

A query is applied to ENA `read_run` rows. ENA's query language carries the well-populated
columns (`library_strategy`, `target_gene`, `country`, `first_public`), and those are pushed
down so a window stays relevant; the fuzzy remainder (region, environment, platform, free
text) is matched here over the row text.

Geography is real on the `read_run` report: it carries `country`, numeric `lat`/`lon`, and a
`location` string in degrees-minutes-seconds. A place is pushed to ENA as a `country`
wildcard. A radius search cannot be pushed (ENA rejects `lat` in a predicate), so the
coordinates come back and the distance is tested here with the haversine formula.

The matches are deliberately simple: they are the prefilter, and a run stays a candidate
until its reads confirm it (the QC stage).
"""

from __future__ import annotations

import math
import re

from pydantic import BaseModel, Field

from ..errors import ConfigError

# The free-text columns a gene/region/term is matched against.
TEXT_FIELDS = (
    "study_title",
    "sample_title",
    "experiment_title",
    "sample_description",
    "study_description",
    "description",
)

# The environment columns an `--env` term is matched against (plus the text fields).
ENV_FIELDS = (
    "environment_biome",
    "environmental_medium",
    "environment_feature",
    "environment_material",
    "local_environmental_context",
    "broad_scale_environmental_context",
    "isolation_source",
)

# A `lat N lon E` string, the form ENA's `location` column uses.
_DMS = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*([NS])\s+([0-9]+(?:\.[0-9]+)?)\s*([EW])")


class GeoFilter(BaseModel):
    place: str | None = None  # country / place name
    near: tuple[float, float] | None = None  # (lat, lon)
    radius_km: float | None = None

    def active(self) -> bool:
        return bool(self.place or self.near or self.radius_km)


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Great-circle distance in kilometres."""
    radius = 6371.0088
    phi1, phi2 = math.radians(lat1), math.radians(lat2)
    dphi = math.radians(lat2 - lat1)
    dlambda = math.radians(lon2 - lon1)
    inner = math.sin(dphi / 2) ** 2 + math.cos(phi1) * math.cos(phi2) * math.sin(dlambda / 2) ** 2
    return 2 * radius * math.asin(math.sqrt(inner))


def row_coordinates(row: dict) -> tuple[float, float] | None:
    """The (lat, lon) of a row: the numeric columns first, else the DMS `location` string."""
    try:
        lat, lon = row.get("lat"), row.get("lon")
        if lat is None or lon is None:
            raise ValueError("no numeric coordinates")
        return (float(lat), float(lon))
    except (TypeError, ValueError):
        pass
    text = f"{row.get('location') or ''} {row.get('location_start') or ''}"
    match = _DMS.search(text)
    if not match:
        return None
    latitude = float(match.group(1)) * (-1.0 if match.group(2) == "S" else 1.0)
    longitude = float(match.group(3)) * (-1.0 if match.group(4) == "W" else 1.0)
    return (latitude, longitude)


class Query(BaseModel):
    """A find query, serialisable so a search can be saved and re-run."""

    text: str | None = None
    target_gene: str | None = None
    region: str | None = None
    environment: str | None = None
    geo: GeoFilter = Field(default_factory=GeoFilter)
    geo_ok: list[str] = Field(default_factory=lambda: ["metadata", "publication"])
    years: tuple[int, int] | None = None
    platform: str | None = None
    min_samples_per_study: int | None = None

    def server_conditions(self) -> list[str]:
        """The ENA query this spec can push down (always amplicon runs as the base)."""
        conditions = ['library_strategy="AMPLICON"']
        if self.target_gene:
            conditions.append(_wildcard("target_gene", self.target_gene))
        if self.geo.place:
            conditions.append(_wildcard("country", self.geo.place))
        if self.years:
            conditions.append(f"first_public>={self.years[0]}-01-01")
            conditions.append(f"first_public<{self.years[1] + 1}-01-01")
        return [condition for condition in conditions if condition]

    def matches_run(self, row: dict) -> bool:
        """Whether one ENA read_run row passes every filter."""
        blob = _blob(row)
        if self.text and self.text.lower() not in blob:
            return False
        if self.target_gene and not (
            _contains(row.get("target_gene"), self.target_gene) or self.target_gene.lower() in blob
        ):
            return False
        if self.region and self.region.lower() not in blob:
            return False
        if self.environment and self.environment.lower() not in _env_blob(row):
            return False
        if self.platform:
            haystack = f"{row.get('instrument_platform') or ''} {row.get('instrument_model') or ''}"
            if not _contains(haystack, self.platform.replace("-", " ")):
                return False
        if self.years and not _year_in_range(row.get("first_public"), self.years):
            return False
        if self.geo.place and not _contains(row.get("country"), self.geo.place):
            return False
        if self.geo.near and self.geo.radius_km:
            coordinates = row_coordinates(row)
            if coordinates is None:
                return False
            if (
                haversine_km(self.geo.near[0], self.geo.near[1], coordinates[0], coordinates[1])
                > self.geo.radius_km
            ):
                return False
        return True


def _wildcard(field: str, value: str) -> str:
    cleaned = str(value).replace('"', "").strip()
    return f'{field}="{cleaned}*"' if cleaned else ""


def _blob(row: dict) -> str:
    return " ".join(str(row.get(field) or "") for field in TEXT_FIELDS).lower()


def _env_blob(row: dict) -> str:
    joined = " ".join(str(row.get(field) or "") for field in ENV_FIELDS)
    return f"{joined} {_blob(row)}".lower()


def _contains(haystack, needle: str) -> bool:
    return str(needle or "").lower() in str(haystack or "").lower()


def _year(value) -> int | None:
    text = str(value or "")
    return int(text[:4]) if text[:4].isdigit() else None


def _year_in_range(value, years: tuple[int, int]) -> bool:
    year = _year(value)
    return year is not None and years[0] <= year <= years[1]


def parse_years(text: str) -> tuple[int, int]:
    """A year or a `start-end` range as a pair. Raises ConfigError on nonsense."""
    text = text.strip()
    try:
        if "-" in text:
            start, _, end = text.partition("-")
            return (int(start), int(end))
        year = int(text)
    except ValueError as error:
        raise ConfigError(f"bad year range {text!r}; use a year or start-end") from error
    return (year, year)


_KEYS = {
    "gene": "target_gene",
    "target_gene": "target_gene",
    "region": "region",
    "env": "environment",
    "environment": "environment",
    "platform": "platform",
    "years": "years",
    "min_samples": "min_samples_per_study",
    "min-samples": "min_samples_per_study",
    "text": "text",
    "geo": "geo_place",
    "country": "geo_place",
    "radius_km": "radius_km",
}


def parse(text: str) -> Query:
    """Parse a short filter string (`gene=16S region=V4 soil`) into a Query.

    Bare words become free text; `key=value` (or `key:value`) sets a field. Unknown keys
    are an error, never silently ignored.
    """
    query = Query()
    for token in text.replace(",", " ").split():
        if "=" not in token and ":" not in token:
            query.text = f"{query.text} {token}".strip() if query.text else token
            continue
        key = token.split("=", 1)[0] if "=" in token else token.split(":", 1)[0]
        value = token.split("=", 1)[1] if "=" in token else token.split(":", 1)[1]
        field = _KEYS.get(key.strip().lower())
        if field is None:
            raise ConfigError(f"unknown find filter {key!r}; known: {', '.join(sorted(_KEYS))}")
        if field == "years":
            query.years = parse_years(value)
        elif field == "min_samples_per_study":
            try:
                query.min_samples_per_study = int(value)
            except ValueError as error:
                raise ConfigError(f"bad min_samples {value!r}") from error
        elif field == "geo_place":
            query.geo.place = value
        elif field == "radius_km":
            try:
                query.geo.radius_km = float(value)
            except ValueError as error:
                raise ConfigError(f"bad radius_km {value!r}") from error
        else:
            setattr(query, field, value)
    return query
