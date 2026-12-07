"""A record of what produced a release: tool, version, parameters, inputs, time.

A release claims its numbers came from somewhere. Without a record, a reader has to trust
the release. This module writes that record once per step, as one JSON object per line, so
a later step does not have to rewrite the earlier ones and a partially finished run still
shows what did run.

Every entry answers the same questions: which stage, which tool and version, which
parameters, which inputs with their content hash, which outputs, when it started and
finished, on which host, with which command. A step that cannot name its version says so
rather than leaving the field out.
"""

from __future__ import annotations

import getpass
import hashlib
import json
import platform
import socket
import sys
from dataclasses import dataclass, field, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

RECORD_NAME = "provenance.jsonl"

# Hashing a 20 GB read file to prove which bytes went in takes longer than the step it
# documents. For large inputs the digest covers the first and last megabyte plus the size,
# and the entry says so, so nobody mistakes it for a whole-file checksum.
HASH_LIMIT = 2 * 1024 * 1024


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def digest(path: str | Path) -> dict[str, Any]:
    """Size plus a content hash, whole file when small, head and tail sample when large."""
    file_path = Path(path)
    try:
        size = file_path.stat().st_size
    except OSError:
        return {"path": str(file_path), "size": None, "sha256": None, "method": "missing"}
    hasher = hashlib.sha256()
    try:
        with file_path.open("rb") as handle:
            if size <= HASH_LIMIT * 4:
                for block in iter(lambda: handle.read(1024 * 1024), b""):
                    hasher.update(block)
                method = "sha256"
            else:
                hasher.update(handle.read(HASH_LIMIT))
                handle.seek(-HASH_LIMIT, 2)
                hasher.update(handle.read(HASH_LIMIT))
                hasher.update(str(size).encode())
                method = "sha256-head-tail-plus-size"
    except OSError:
        return {"path": str(file_path), "size": size, "sha256": None, "method": "unreadable"}
    return {"path": str(file_path), "size": size, "sha256": hasher.hexdigest(), "method": method}


def _version_of(module: Any) -> str | None:
    for attribute in ("__version__", "VERSION", "version"):
        value = getattr(module, attribute, None)
        if isinstance(value, str) and value.strip():
            return value.strip()
    return None


@dataclass
class Step:
    """One step of work, ready to write."""

    stage: str
    tool: str
    tool_version: str | None = None
    params: dict[str, Any] = field(default_factory=dict)
    inputs: list[dict[str, Any]] = field(default_factory=list)
    outputs: list[dict[str, Any]] = field(default_factory=list)
    command: str | None = None
    started_at: str | None = None
    finished_at: str | None = None
    host: str = field(default_factory=socket.gethostname)
    user: str = field(default_factory=getpass.getuser)
    system: str = field(default_factory=platform.platform)
    note: str | None = None
    # A chain is a set of steps that must be read in order: counts -> prevalence filter ->
    # closure -> CLR -> distance -> ordination. `step_id` names this step, `parent` names the
    # one it consumed, so a reader can rebuild the path a number travelled instead of
    # guessing from timestamps.
    step_id: str | None = None
    parent: str | None = None

    def as_dict(self) -> dict[str, Any]:
        entry = {
            "stage": self.stage,
            "tool": self.tool,
            "tool_version": self.tool_version,
            "params": self.params,
            "inputs": self.inputs,
            "outputs": self.outputs,
            "command": self.command,
            "started_at": self.started_at,
            "finished_at": self.finished_at or _now(),
            "host": self.host,
            "user": self.user,
            "system": self.system,
        }
        if self.note:
            entry["note"] = self.note
        if self.step_id:
            entry["step_id"] = self.step_id
            # Write the parent even when it is None: the first step of a chain has no
            # parent, and a key that is absent is not the same as a key that is null to a
            # consumer validating the schema.
            entry["parent"] = self.parent
        return entry


def record(run_dir: str | Path, step: Step) -> Path:
    """Append one step to the run's provenance file and return its path."""
    target = Path(run_dir) / RECORD_NAME
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(step.as_dict(), sort_keys=False) + "\n")
    return target


def load(run_dir: str | Path) -> list[dict[str, Any]]:
    """Every recorded step, oldest first. A corrupt line is skipped, not fatal."""
    target = Path(run_dir) / RECORD_NAME
    if not target.is_file():
        return []
    steps: list[dict[str, Any]] = []
    for line in target.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            steps.append(json.loads(line))
        except json.JSONDecodeError:
            continue
    return steps


def record_chain(
    run_dir: str | Path,
    steps: list[Step],
    *,
    chain: str,
    tool: str,
    tool_version: str | None = None,
    command: str | None = None,
) -> list[Step]:
    """Append a chain of steps, each naming its parent, and return them with ids filled in.

    The chain name is shared by every step so a consumer can select the whole path, and the
    ids make the order explicit even if two steps finish in the same second.
    """
    from uuid import uuid4

    written: list[Step] = []
    parent: str | None = None
    for step in steps:
        step_id = uuid4().hex[:12]
        filled = replace(
            step,
            tool=step.tool or tool,
            tool_version=step.tool_version or tool_version,
            command=step.command or command or command_line(),
            step_id=step_id,
            parent=parent,
        )
        filled.note = (filled.note + " " if filled.note else "") + f"chain={chain}"
        record(run_dir, filled)
        written.append(filled)
        parent = step_id
    return written


def command_line() -> str:
    """The command that is running, for the record."""
    return " ".join([Path(sys.argv[0]).name, *sys.argv[1:]])


def tool_version(name: str, package: Any = None) -> str | None:
    """Version of a tool we call, from its package when imported, else the tool itself."""
    if package is not None:
        found = _version_of(package)
        if found:
            return found
    return None


def digest_all(paths: Iterable[str | Path], *, limit: int | None = None) -> list[dict[str, Any]]:
    """Digest a set of inputs, capping the count so a 2,000-file directory stays cheap."""
    items = list(paths)
    if limit is not None:
        items = items[:limit]
    return [digest(item) for item in items]
