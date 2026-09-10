"""Subfragment checker: map a primer pair to a 16S V-region."""

from __future__ import annotations


def identify_subfragment(primers: list[str]) -> str | None:  # pragma: no cover - P1
    """Return the subfragment (e.g. V4) implied by a primer pair."""
    raise NotImplementedError("port subfragment mapping in P1")
