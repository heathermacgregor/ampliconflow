"""Analysis engines (vsearch, dada2/qiime2, cutadapt) behind one interface."""

from __future__ import annotations

from ..errors import EngineNotAvailable

KNOWN = ("vsearch", "dada2", "cutadapt")


def available() -> dict[str, bool]:  # pragma: no cover - P1
    """Detect which engines are installed (binary on PATH / importable)."""
    return {name: False for name in KNOWN}


def require(name: str) -> None:  # pragma: no cover - P1
    if name not in KNOWN:
        raise EngineNotAvailable(f"unknown engine: {name}")
    raise EngineNotAvailable(f"engine '{name}' not available; see DESIGN.md section 10")
