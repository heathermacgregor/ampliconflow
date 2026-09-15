"""API keys and the contact address, from the environment or a local secrets file.

Keys never belong in the repo. Precedence is the process environment first, then one file
outside the tree (`~/.config/ampliconflow/secrets.env`, overridable with
`AMPLICONFLOW_SECRETS`), which is where a cluster keeps them at mode 600. A missing file is
not an error: the source that wants the key simply reports itself unavailable.
"""

from __future__ import annotations

import os
from pathlib import Path

SECRETS_ENV = "AMPLICONFLOW_SECRETS"
DEFAULT_SECRETS = Path.home() / ".config" / "ampliconflow" / "secrets.env"
CONTACT_ENV = "AMPLICONFLOW_CONTACT"
DEFAULT_CONTACT = "macgregor@berkeley.edu"  # the polite contact the open APIs ask for


def secrets_path() -> Path:
    """Where the secrets file lives."""
    return Path(os.environ.get(SECRETS_ENV, DEFAULT_SECRETS))


def read_secrets(path: str | Path | None = None) -> dict[str, str]:
    """`KEY=VALUE` lines from the file. Missing file reads as empty, never an exception."""
    source = Path(path) if path else secrets_path()
    values: dict[str, str] = {}
    if not source.is_file():
        return values
    for line in source.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, _, value = line.partition("=")
        values[key.strip()] = value.strip().strip('"').strip("'")
    return values


def get_secret(name: str, path: str | Path | None = None) -> str | None:
    """One key: the environment wins, then the secrets file, then nothing."""
    value = os.environ.get(name)
    if value:
        return value
    return read_secrets(path).get(name) or None


def contact() -> str:
    """The email the open APIs want for polite use."""
    return os.environ.get(CONTACT_ENV) or DEFAULT_CONTACT
