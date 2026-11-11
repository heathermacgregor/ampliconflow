"""The full-text store: fetch once, parse later, hand out chunks."""

from __future__ import annotations

import json
from pathlib import Path

from ampliconflow.enrich.fulltext_store import (
    chunks_for,
    iter_chunks,
    read_text,
    store_full_text,
    stored_texts,
)


def test_store_writes_payload_and_provenance(tmp_path: Path):
    stored = store_full_text(tmp_path, accession="PRJEB1", payload="<article>hi</article>",
                             kind="jats", source="europepmc",
                             url="https://example.org/x.xml", pmcid="PMC1")
    assert stored.path.exists() and stored.path.suffix == ".xml"
    assert stored.path.read_text() == "<article>hi</article>"
    record = json.loads(stored.sidecar.read_text())
    assert record["source"] == "europepmc"
    assert record["sha256"] and record["bytes"] == len("<article>hi</article>")
    assert record["retrieved_at"]


def test_stored_texts_reads_back_the_sidecar(tmp_path: Path):
    store_full_text(tmp_path, accession="PRJEB1", payload=b"%PDF-1.4 junk", kind="pdf",
                    source="unpaywall", doi="10.1/x")
    items = stored_texts(tmp_path, "PRJEB1")
    assert len(items) == 1
    assert items[0].path.suffix == ".pdf"
    assert items[0].source == "unpaywall"


def test_a_crash_cannot_leave_a_partial_file(tmp_path: Path):
    store_full_text(tmp_path, accession="PRJEB1", payload="one", kind="jats", source="europepmc")
    store_full_text(tmp_path, accession="PRJEB1", payload="two", kind="jats", source="europepmc")
    leftovers = list((tmp_path / "PRJEB1").glob("*.part"))
    assert leftovers == []


def test_chunks_respect_the_bound_and_lose_nothing():
    text = ("a" * 900 + "\n\n") * 6
    chunks = list(iter_chunks(text, max_chars=1000))
    assert all(len(c[3]) <= 1000 for c in chunks)
    assert "".join(c[3] for c in chunks) == text
    assert [c[0] for c in chunks] == list(range(len(chunks)))


def test_a_single_long_paragraph_is_cut_at_the_limit():
    text = "x" * 2500
    chunks = list(iter_chunks(text, max_chars=1000))
    assert len(chunks) == 3
    assert all(len(c[3]) <= 1000 for c in chunks)
    assert "".join(c[3] for c in chunks) == text


def test_chunks_for_walks_every_stored_payload(tmp_path: Path):
    store_full_text(tmp_path, accession="PRJEB1", payload="first paper\n\nbody",
                    kind="jats", source="europepmc")
    store_full_text(tmp_path, accession="PRJEB1", payload="second paper", kind="text",
                    source="pdftotext", doi="10.1/y")
    seen = [(path.name, index, chunk) for path, index, chunk in chunks_for(tmp_path, "PRJEB1")]
    text = "".join(chunk for _p, _i, chunk in seen)
    assert "first paper" in text and "second paper" in text
    assert {name for name, _i, _c in seen} == {p.name for p in (tmp_path / "PRJEB1").glob("*.xml")} | \
        {p.name for p in (tmp_path / "PRJEB1").glob("*.txt")}


def test_reading_a_text_file_decodes_it(tmp_path: Path):
    path = tmp_path / "note.txt"
    path.write_text("héllo", encoding="utf-8")
    assert read_text(path) == "héllo"
