"""The manifest name is a contract: read the gzipped form a large run writes.

2026-09-19, Lawrencium: 42 tasks across the two arrays failed with
"no run manifest at <run-dir>/manifest.json" while the run directory held
manifest.json.gz, because the pretty manifest passed the 1 MB plain-size
threshold. The writer's size policy and the readers' fixed name disagreed.
"""

from __future__ import annotations

import gzip
import os

from ampliconflow.publish.validate import validate_release
from ampliconflow.storage import formats


def test_resolve_json_finds_the_gzipped_companion(tmp_path):
    plain = tmp_path / "manifest.json"
    assert formats.resolve_json(plain) == plain
    with gzip.open(tmp_path / "manifest.json.gz", "wt") as handle:
        handle.write("{}")
    assert formats.resolve_json(plain) == tmp_path / "manifest.json.gz"


def test_resolve_json_takes_the_newer_of_two(tmp_path):
    """With both names on disk one is stale, and the reader must take the newer one."""
    plain = tmp_path / "x.json"
    gzipped = tmp_path / "x.json.gz"
    plain.write_text("{}")
    with gzip.open(gzipped, "wt") as handle:
        handle.write("{}")
    os.utime(plain, (1000, 1000))
    os.utime(gzipped, (2000, 2000))
    assert formats.resolve_json(plain) == gzipped
    os.utime(gzipped, (500, 500))
    os.utime(plain, (1500, 1500))
    assert formats.resolve_json(plain) == plain


def test_write_json_stays_plain_when_gzipping_is_off(tmp_path):
    path = tmp_path / "manifest.json"
    written = formats.write_json(path, {"x": "y" * 4096}, pretty_under_bytes=None)
    assert written == path
    assert not (tmp_path / "manifest.json.gz").exists()


def test_a_gzipped_release_manifest_is_found(tmp_path):
    release = tmp_path / "release"
    release.mkdir()
    with gzip.open(release / "manifest.json.gz", "wt") as handle:
        handle.write('{"study_accession": "PRJEB1"}')
    problems = validate_release(release)
    assert not any("no manifest.json" in problem for problem in problems)
