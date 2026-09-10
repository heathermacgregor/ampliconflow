"""Configuration: one object, all paths derived from it (no hardcoded homes)."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

from pydantic import BaseModel, Field

DEFAULT_ROOT = Path(
    os.environ.get("AMPLICONFLOW_ROOT", Path.home() / ".local" / "share" / "ampliconflow")
)


def _default_tmp_dir() -> Path | None:
    """Scratch directory from the environment, if set."""
    value = os.environ.get("AMPLICONFLOW_TMP_DIR")
    return Path(value) if value else None


class Config(BaseModel):
    """Runtime configuration. Single-user first, multi-user ready seams."""

    root: Path = Field(default=DEFAULT_ROOT, description="State root directory")
    cache_enabled: bool = Field(default=True, description="Use the local metadata cache")
    cache_ttl_days: int = Field(default=7, description="Cache freshness window")
    tmp_dir: Path | None = Field(
        default_factory=_default_tmp_dir,
        description="Scratch directory; defaults to <system temp>/ampliconflow",
    )
    verbose: int = Field(default=0)

    def path(self, *parts: str) -> Path:
        """Resolve a path under the state root (cache/, refs/, runs/, selections/)."""
        p = self.root.joinpath(*parts)
        p.parent.mkdir(parents=True, exist_ok=True)
        return p

    def tmp_path(self) -> Path:
        """Resolved scratch directory, created on first use.

        Never assume /tmp: the location is user-settable via AMPLICONFLOW_TMP_DIR,
        the --tmp-dir flag, or this config field.
        """
        base = self.tmp_dir or Path(tempfile.gettempdir()) / "ampliconflow"
        base.mkdir(parents=True, exist_ok=True)
        return base
