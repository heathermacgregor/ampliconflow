"""What this machine can reasonably do, for the `auto` preset (docs/config-plan.md).

Detection is best-effort and never fatal: a machine whose resources cannot be read falls
back to conservative values, and every value it suggests is overridable. Nothing here
changes behaviour on its own - it only feeds a suggestion the user can ignore.
"""

from __future__ import annotations

import os
from dataclasses import dataclass

MAX_AUTO_THREADS = 8


@dataclass(frozen=True)
class Machine:
    """Cores and memory as seen from this process."""

    cores: int
    memory_bytes: int | None = None

    @property
    def memory_gib(self) -> float | None:
        return None if self.memory_bytes is None else self.memory_bytes / 1024**3


def cores() -> int:
    """Usable CPUs, honouring a scheduler affinity mask when the platform has one."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return max(1, os.cpu_count() or 1)


def memory_bytes() -> int | None:
    """Total physical memory from /proc/meminfo, or None where that does not exist."""
    try:
        with open("/proc/meminfo", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("MemTotal:"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        return None
    return None


def detect() -> Machine:
    return Machine(cores=cores(), memory_bytes=memory_bytes())


def suggest_threads(machine: Machine) -> int:
    """Leave a core for the system, cap the rest, and never go below one."""
    if machine.cores <= 1:
        return 1
    return max(1, min(machine.cores - 1, MAX_AUTO_THREADS))


def suggest_preset(machine: Machine) -> str:
    """The preset an unconfigured run should start from on this machine."""
    gib = machine.memory_gib
    if machine.cores <= 2 or (gib is not None and gib < 8):
        return "small-machine"
    if machine.cores >= 8 and (gib is None or gib >= 16):
        return "thorough"
    return "balanced"
