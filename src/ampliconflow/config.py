"""Configuration: one object, all paths derived from it (no hardcoded homes).

Three layers sit under the CLI flags, lowest first:

1. built-in defaults (the `balanced` settings),
2. a named preset (`auto` reads the machine; see `presets.py`),
3. a TOML config file (`settings` table plus an optional `preset` key).

Environment variables and then CLI flags override all of that. The precedence and the
reasoning are in docs/config-plan.md. Nothing is hidden: `ampflow config show` prints the
resolved values and where each came from, and every value has a flag.
"""

from __future__ import annotations

import os
import tempfile
from pathlib import Path
from typing import Any

from pydantic import BaseModel, Field

from . import presets

DEFAULT_ROOT = Path(
    os.environ.get("AMPLICONFLOW_ROOT", Path.home() / ".local" / "share" / "ampliconflow")
)
CONFIG_ENV = "AMPLICONFLOW_CONFIG"
PRESET_ENV = "AMPLICONFLOW_PRESET"
SETTINGS_ENV_PREFIX = "AMPLICONFLOW_"

try:  # Python 3.11+
    import tomllib
except ModuleNotFoundError:  # pragma: no cover - Python 3.10 only
    import tomli as tomllib  # type: ignore[import-not-found,no-redef]


def _default_tmp_dir() -> Path | None:
    """Scratch directory from the environment, if set.

    `AMPLICONFLOW_TMP_DIR` wins; then a cluster's node-local scratch (`SLURM_TMPDIR`),
    which is the right place to write on a compute node.
    """
    for name in ("AMPLICONFLOW_TMP_DIR", "SLURM_TMPDIR"):
        value = os.environ.get(name)
        if value:
            return Path(value)
    return None


def default_config_path() -> Path:
    """Where a config file lives when none is named: $XDG_CONFIG_HOME or ~/.config."""
    base = os.environ.get("XDG_CONFIG_HOME") or (Path.home() / ".config")
    return Path(base) / "ampliconflow" / "config.toml"


class Settings(BaseModel):
    """Every run knob, at its balanced default. Presets, the config file and the CLI
    override subsets; the defaults are the shipped answer when nothing is configured."""

    # sampling and QC
    max_reads: int = 2_000
    method: str = "auto"
    qc_window: int = 100
    qc_mismatches: int = 2
    qc_error_rate: float = 0.10
    qc_anchor_tolerance: int = 5
    min_rate: float = 0.5
    # the marker the reads are expected to be, and gate thresholds
    marker: str = "16S"
    min_marker_rate: float = 0.5
    min_reads: int = 100
    phix_fail: float = 0.01
    adapter_warn: float = 0.05
    q30_warn: float = 0.70
    n_rate_warn: float = 0.01
    # trimming and merging
    do_trim: bool = True
    lead_trim: bool | None = None
    # Quality-aware trimming (QC-3), opt-in: cut low-quality 3' bases by a Phred floor
    # and/or an expected-error cap before the feature stages.
    max_ee: float | None = None
    min_quality: int | None = None
    do_merge: bool = True
    merge_min_overlap: int = 10
    merge_mismatches: int = 10
    merge_error_rate: float = 0.10
    # engines and the feature table
    engine: str | None = None
    table_mode: str = "asv"
    cluster_identity: float = 0.97
    min_feature_size: int = 8
    sintax_cutoff: float = 0.80
    taxonomy_ref: str | None = None
    keep_intermediates: bool = False
    # table output and machine
    table_format: str = "parquet"
    feature_reads: str = "auto"
    # Reads written for the feature stages; None uses every read. `max_reads` bounds the QC
    # sampling only, because truncating the table is a head slice, not a subsample.
    table_max_reads: int | None = None
    jobs: int = 1
    threads: int = 2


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
    as_json: bool = Field(default=False, description="Machine-readable output")
    preset: str = Field(default=presets.DEFAULT_PRESET, description="Resolved preset name")
    config_path: Path | None = Field(default=None, description="Config file actually read")
    settings: Settings = Field(default_factory=Settings)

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


def read_config_file(path: Path) -> dict[str, Any]:
    """A config file as a mapping; an absent file is an empty mapping."""
    if not path.is_file():
        return {}
    with path.open("rb") as handle:
        return tomllib.load(handle)


def _settings_from_env(env) -> dict[str, Any]:
    """Settings overridden by AMPLICONFLOW_<FIELD> environment variables."""
    values: dict[str, Any] = {}
    for field in Settings.model_fields:
        key = SETTINGS_ENV_PREFIX + field.upper()
        if key in env:
            values[field] = env[key]
    return values


def resolve_config(
    *,
    config_path: str | Path | None = None,
    preset: str | None = None,
    root: str | Path | None = None,
    tmp_dir: str | Path | None = None,
    no_cache: bool = False,
    verbose: int = 0,
    as_json: bool = False,
    env: Any = None,
) -> Config:
    """Build the effective configuration from the whole precedence chain.

    defaults < preset < config file < environment < explicit arguments.
    """
    env = os.environ if env is None else env

    candidate = Path(config_path) if config_path else None
    if candidate is None and CONFIG_ENV in env:
        candidate = Path(env[CONFIG_ENV])
    if candidate is None:
        candidate = default_config_path()
    file_values = read_config_file(candidate)

    # Preset: explicit > environment > config file > auto.
    chosen_preset = (
        preset or env.get(PRESET_ENV) or file_values.get("preset") or presets.DEFAULT_PRESET
    )
    resolved = presets.resolve(chosen_preset)

    # Settings: defaults < preset < file < environment.
    merged: dict[str, Any] = dict(resolved.settings)
    merged.update(file_values.get("settings", {}))
    merged.update(_settings_from_env(env))
    settings = Settings(**merged)

    config = Config(
        root=Path(root) if root else DEFAULT_ROOT,
        cache_enabled=not no_cache,
        cache_ttl_days=int(env.get("AMPLICONFLOW_CACHE_TTL_DAYS", 7)),
        tmp_dir=Path(tmp_dir) if tmp_dir else _default_tmp_dir(),
        verbose=verbose,
        as_json=as_json,
        preset=resolved.name,
        config_path=candidate if candidate.is_file() else None,
        settings=settings,
    )
    return config
