"""16S sequence checker: decide whether a read/amplicon is 16S rRNA."""

from __future__ import annotations

from ..models import QcVerdict


def check_16s(sequence: str) -> QcVerdict:  # pragma: no cover - P1 (port existing code)
    """Return a verdict labelling the sequence as 16S or not, with evidence."""
    raise NotImplementedError("port the existing 16S sequence checker in P1")
