"""Primer checker: IUPAC-aware forward/reverse primer detection."""

from __future__ import annotations


def detect_primers(sequence: str) -> list[str]:  # pragma: no cover - P1 (port existing DB)
    """Detect known primers in a sequence; returns primer names."""
    raise NotImplementedError("port primer DB + detection in P1")
