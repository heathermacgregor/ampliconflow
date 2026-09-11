"""Analysis engines (vsearch, dada2/qiime2, cutadapt) behind one interface.

An engine is optional and detected at runtime. `core` never imports an engine: a caller
asks for one by name, gets it when the binary is present, and gets an actionable error when
it is not. Every engine can report its version, which the run manifest keeps.
"""

from __future__ import annotations

import shutil
import subprocess
from typing import Protocol

from ..errors import EngineNotAvailable

# Engine name -> (the binary, the argument that prints the version).
KNOWN: dict[str, tuple[str, tuple[str, ...]]] = {
    "vsearch": ("vsearch", ("--version",)),
    "cutadapt": ("cutadapt", ("--version",)),
    "dada2": ("Rscript", ("-e", "cat(as.character(packageVersion('dada2')))")),
}


class Runner(Protocol):
    """Run an external command and return (returncode, stdout, stderr)."""

    def __call__(self, argv: list[str]) -> tuple[int, str, str]: ...


def subprocess_runner(argv: list[str]) -> tuple[int, str, str]:
    """The default runner: run argv, capture text output, never raise on a bad exit."""
    proc = subprocess.run(argv, capture_output=True, text=True, check=False)
    return proc.returncode, proc.stdout, proc.stderr


def which(name: str) -> str | None:
    """Where the engine's binary is, or None. Split out so tests can replace it."""
    return shutil.which(name)


def available(*, finder=which) -> dict[str, bool]:
    """Which of the known engines are installed."""
    return {name: finder(binary) is not None for name, (binary, _) in KNOWN.items()}


def version(name: str, *, runner: Runner | None = None, finder=which) -> str | None:
    """The installed engine's version string, or None when it is not installed."""
    if name not in KNOWN:
        raise EngineNotAvailable(f"unknown engine: {name}")
    binary, flag = KNOWN[name]
    if finder(binary) is None:
        return None
    code, out, err = (runner or subprocess_runner)([binary, *flag])
    if code != 0:
        return None
    lines = (out or err).strip().splitlines()
    return lines[0].strip() if lines else None


def require(name: str, *, finder=which) -> None:
    """Raise EngineNotAvailable unless the engine is installed."""
    if name not in KNOWN:
        raise EngineNotAvailable(f"unknown engine: {name}")
    binary, _ = KNOWN[name]
    if finder(binary) is None:
        raise EngineNotAvailable(
            f"engine '{name}' not available; install it or see DESIGN.md section 10"
        )
