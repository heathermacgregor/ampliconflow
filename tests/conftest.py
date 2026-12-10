"""Shared test fixtures."""

from __future__ import annotations

import pytest

from ampliconflow import config as _config


@pytest.fixture(autouse=True)
def isolate_reference_root(tmp_path, monkeypatch):
    """Keep the machine reference set out of tests.

    The pipeline resolves a marker registered reference (16S -> gsr-full, ITS -> unite)
    from the configured root when the caller gives none. A developer machine has those
    files under the real root, so a test would align its mock reads against a real UDB
    and change the verdict. Point the root at an empty directory: no reference is found,
    the default stays None, and a test that wants a reference passes one itself.
    """
    monkeypatch.setattr(_config, "DEFAULT_ROOT", tmp_path / "ampliconflow-root")
