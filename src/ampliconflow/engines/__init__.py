"""Analysis engines (vsearch, dada2/qiime2, cutadapt) behind one interface.

An engine is optional and detected at runtime. `core` never imports an engine: a caller
asks for one by name, gets it when the binary is present, and gets an actionable error when
it is not. Every engine can report its version, which the run manifest keeps.
"""

from __future__ import annotations

import re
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


# A version token: 2.28.1, 4.6, 1.2. The optional `v` makes `v2.28.1` match.
_VERSION = re.compile(r"v?(\d+\.\d+(?:\.\d+)*)")


def _parse_version(binary: str, out: str | None, err: str | None) -> str | None:
    """The version token, from both streams.

    vsearch writes its version banner to stderr and its citation to stdout, so a
    reader that looks only at stdout returns the citation. Prefer a line that names
    the binary, then the first line carrying a version token.
    """
    text = "\n".join(part for part in (out, err) if part)
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    for line in lines:
        if binary.lower() in line.lower():
            match = _VERSION.search(line)
            if match:
                return match.group(1)
    for line in lines:
        match = _VERSION.search(line)
        if match:
            return match.group(1)
    return None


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
    return _parse_version(binary, out, err)


def require(name: str, *, finder=which) -> None:
    """Raise EngineNotAvailable unless the engine is installed."""
    if name not in KNOWN:
        raise EngineNotAvailable(f"unknown engine: {name}")
    binary, _ = KNOWN[name]
    if finder(binary) is None:
        raise EngineNotAvailable(
            f"engine '{name}' not available; install it or see DESIGN.md section 10"
        )
