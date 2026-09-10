"""Configuration: one object, all paths derived from it (no hardcoded homes)."""

from __future__ import annotations

import os
from pathlib import Path

from pydantic import BaseModel, Field

DEFAULT_ROOT = Path(
    os.environ.get("AMPLICONFLOW_ROOT", Path.home() / ".local" / "share" / "ampliconflow")
)


class Config(BaseModel):
    """Runtime configuration. Single-user first, multi-user ready seams."""

    root: Path = Field(default=DEFAULT_ROOT, description="State root directory")
    cache_enabled: bool = Field(default=True, description="Use the local metadata cache")
    cache_ttl_days: int = Field(default=7, description="Cache freshness window")
    verbose: int = Field(default=0)

    def path(self, *parts: str) -> Path:
        """Resolve a path under the state root (cache/, refs/, runs/, selections/)."""
        p = self.root.joinpath(*parts)
        p.parent.mkdir(parents=True, exist_ok=True)
        return p
