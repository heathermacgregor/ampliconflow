"""Query/filter specification for `ampflow find` (P2).

A query is applied to ENA `read_run` rows. ENA's own query language covers
`library_strategy` and `instrument_platform`, and this layer adds the fuzzy fields the
repository cannot express well: the target gene, the region, the environment, and a year
range. Geography needs per-sample coordinates, which the `read_run` report does not carry,
so a geo filter is refused with a clear message rather than silently ignored.

The matches are deliberately simple substring tests over a row's text fields; they are the
prefilter, and a run is only a candidate until its reads confirm it (the QC stage).
"""

from __future__ import annotations

from pydantic import BaseModel, Field

from ..errors import ConfigError

# The free-text columns a gene/region/environment/term is matched against.
TEXT_FIELDS = (
    "study_title",
    "sample_title",
    "experiment_title",
    "sample_description",
    "study_description",
    "description",
)


class GeoFilter(BaseModel):
    place: str | None = None  # country / place name
    near: tuple[float, float] | None = None  # (lat, lon)
    radius_km: float | None = None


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

    def geo_unsupported(self) -> str | None:
        """The reason a geography filter cannot run yet, or None when none was asked for."""
        if self.geo.place or self.geo.near or self.geo.radius_km:
            return (
                "geography filters are not supported yet: the ENA read_run report carries no "
                "coordinates. Filter with --gene/--region/--env/--platform/--years instead."
            )
        return None

    def matches_run(self, row: dict) -> bool:
        """Whether one ENA read_run row passes every filter (substring tests)."""
        blob = _blob(row)
        if self.text and self.text.lower() not in blob:
            return False
        if self.target_gene and not (
            _contains(row.get("target_gene"), self.target_gene)
            or self.target_gene.lower() in blob
        ):
            return False
        if self.region and self.region.lower() not in blob:
            return False
        if self.environment and self.environment.lower() not in blob:
            return False
        if self.platform:
            haystack = f"{row.get('instrument_platform') or ''} {row.get('instrument_model') or ''}"
            if not _contains(haystack, self.platform.replace("-", " ")):
                return False
        if self.years and not _year_in_range(row.get("first_public"), self.years):
            return False
        return True


def _blob(row: dict) -> str:
    return " ".join(str(row.get(field) or "") for field in TEXT_FIELDS).lower()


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
            raise ConfigError(
                f"unknown find filter {key!r}; known: {', '.join(sorted(_KEYS))}"
            )
        if field == "years":
            query.years = parse_years(value)
        elif field == "min_samples_per_study":
            try:
                query.min_samples_per_study = int(value)
            except ValueError as error:
                raise ConfigError(f"bad min_samples {value!r}") from error
        else:
            setattr(query, field, value)
    return query
