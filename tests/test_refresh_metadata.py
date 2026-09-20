"""Re-reading a study's sample rows fills in the fields the ingest did not ask for."""

from __future__ import annotations

import json
from pathlib import Path

from ampliconflow.enrich.refresh import refresh_metadata


class _StubSource:
    def __init__(self, rows):
        self.rows = rows

    def sample_rows(self, accession, **kwargs):
        return self.rows


def _write(path: Path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload))


def test_a_stale_table_gains_the_title_and_keeps_what_it_had(tmp_path):
    _write(
        tmp_path / "metadata" / "PRJTEST.samples.json",
        {"S1": {"sample_accession": "S1", "source": "ena", "environment": "forest"}},
    )
    source = _StubSource(
        {
            "S1": {
                "sample_accession": "S1",
                "sample_title": "Pi06d.f",
                "sample_alias": "Pi06d.f",
                "country": "Netherlands",
            }
        }
    )
    summary = refresh_metadata(tmp_path, "PRJTEST", source=source)
    stored = json.loads((tmp_path / "metadata" / "PRJTEST.samples.json").read_text())
    assert stored["S1"]["sample_title"] == "Pi06d.f"
    assert stored["S1"]["sample_alias"] == "Pi06d.f"
    assert stored["S1"]["source"] == "ena"
    assert stored["S1"]["environment"] == "forest"
    assert "sample_title" in summary["fields_added"]
    assert summary["titles_added"] == 1
    assert (tmp_path / "metadata" / "PRJTEST.samples.json.bak").exists()


def test_a_sample_the_archive_no_longer_returns_is_kept(tmp_path):
    _write(tmp_path / "metadata" / "PRJTEST.samples.json", {"S1": {"sample_accession": "S1"}})
    source = _StubSource({"S2": {"sample_accession": "S2", "sample_title": "Pi01a.f"}})
    refresh_metadata(tmp_path, "PRJTEST", source=source)
    stored = json.loads((tmp_path / "metadata" / "PRJTEST.samples.json").read_text())
    assert sorted(stored) == ["S1", "S2"]


def test_the_submitted_attributes_are_carried(tmp_path):
    source = _StubSource({"S1": {"sample_accession": "S1", "attributes": {"sample id": "Pi01a"}}})
    refresh_metadata(tmp_path, "PRJTEST", source=source)
    stored = json.loads((tmp_path / "metadata" / "PRJTEST.samples.json").read_text())
    assert stored["S1"]["attributes"] == {"sample id": "Pi01a"}


def test_no_backup_when_asked(tmp_path):
    _write(tmp_path / "metadata" / "PRJTEST.samples.json", {"S1": {"sample_accession": "S1"}})
    refresh_metadata(tmp_path, "PRJTEST", source=_StubSource({}), backup=False)
    assert not (tmp_path / "metadata" / "PRJTEST.samples.json.bak").exists()


def test_the_attribute_fetch_can_be_left_out(tmp_path):
    """A batch pass asks the portal row alone: one request per study, not the XML as well."""

    class _Recording:
        def __init__(self):
            self.seen = None

        def sample_rows(self, accession, attributes=True):
            self.seen = attributes
            return {"S1": {"sample_accession": "S1", "sample_title": "Pi06d.f"}}

    source = _Recording()
    refresh_metadata(tmp_path, "PRJTEST", source=source, attributes=False)
    assert source.seen is False
