"""Named presets and the machine-aware `auto` (docs/config-plan.md).

A preset is a bundle of run settings. `balanced` is the shipped default, so a preset only
names what it changes. `auto` is the default when nothing is configured: it reads the
machine and starts from a fitting preset, which is the "suggest a default" behaviour.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Any

from . import resources
from .errors import ConfigError


@dataclass(frozen=True)
class Preset:
    name: str
    description: str
    quality: str  # "good" or "reduced"
    settings: dict[str, Any]


PRESETS: dict[str, Preset] = {
    "balanced": Preset(
        name="balanced",
        description="Sane defaults: 2000 reads sampled, 8-read feature floor, ASV table.",
        quality="good",
        settings={},
    ),
    "fast": Preset(
        name="fast",
        description="Fast and rough: less sampling, coarser features. Lower confidence.",
        quality="reduced",
        settings={
            "max_reads": 500,
            "qc_window": 50,
            "min_feature_size": 20,
            "sintax_cutoff": 0.70,
        },
    ),
    "thorough": Preset(
        name="thorough",
        description="Deep sampling and rare-feature retention. Heavier and slower.",
        quality="good",
        settings={"max_reads": 20_000, "qc_window": 150, "min_feature_size": 4},
    ),
    "small-machine": Preset(
        name="small-machine",
        description="Low-memory, few cores: one thread, shallower sampling.",
        quality="good",
        settings={"max_reads": 1_000, "threads": 1},
    ),
}

DEFAULT_PRESET = "auto"


def names() -> list[str]:
    return [DEFAULT_PRESET, *PRESETS]


def _slurm_cpus() -> int | None:
    """The cores Slurm gave this job, when running under Slurm."""
    value = os.environ.get("SLURM_CPUS_ON_NODE") or os.environ.get("SLURM_CPUS_PER_TASK")
    try:
        return int(value) if value else None
    except ValueError:
        return None


def resolve(name: str, machine: resources.Machine | None = None) -> Preset:
    """A preset by name, resolving `auto` against the machine.

    Under Slurm the allocation, not the node, is what counts: `auto` sizes threads and
    parallel runs from `SLURM_CPUS_ON_NODE` so a job never oversubscribes its cpus.
    """
    if name == DEFAULT_PRESET:
        cpus = _slurm_cpus()
        if cpus:
            machine = resources.detect()
            chosen = resources.suggest_preset(machine)
            base = PRESETS[chosen]
            threads = max(1, min(cpus // 2, resources.MAX_AUTO_THREADS))
            jobs = max(1, cpus // threads)
            return Preset(
                name=DEFAULT_PRESET,
                description=(
                    f"auto under Slurm -> {chosen} ({cpus} cpus: {jobs} runs x {threads} threads)"
                ),
                quality=base.quality,
                settings={**base.settings, "threads": threads, "jobs": jobs},
            )
        machine = machine or resources.detect()
        chosen = resources.suggest_preset(machine)
        base = PRESETS[chosen]
        threads = resources.suggest_threads(machine)
        return Preset(
            name=DEFAULT_PRESET,
            description=(
                f"auto on this machine -> {chosen} ({machine.cores} cores, {threads} threads)"
            ),
            quality=base.quality,
            settings={**base.settings, "threads": threads},
        )
    if name not in PRESETS:
        raise ConfigError(f"unknown preset: {name!r} (choose from {', '.join(names())})")
    return PRESETS[name]
