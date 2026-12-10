"""Primer-like end sequences, and the local primer database."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from ampliconflow.qc import primer_data
from ampliconflow.qc.primer_discovery import discover

# A 20-mer that is not in the probeBase snapshot, in a plausible GC band.
NOVEL = "ACGTTGCAAGGTCCTAGCAT"
CORE = "GACGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAACGAGAAAGCCCTTCGGGGTGAGTAAAGTGC"
KNOWN_5 = "AGAGTTTGATCCTGGCTCAG"  # 27F site


def write_fastq(path: Path, reads: list[str]) -> Path:
    payload = "".join(
        f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(reads, start=1)
    )
    path.write_text(payload)
    return path


def test_finds_an_unlisted_end_sequence(tmp_path: Path) -> None:
    reads = [NOVEL + CORE + "TTAGATACCCTTGTAGTCC"] * 50
    path = write_fastq(tmp_path / "reads.fastq", reads)
    found = discover(path, max_reads=100, min_rate=0.5)
    assert found
    assert found[0].sequence == NOVEL
    assert found[0].end == "5prime"
    assert found[0].rate == pytest.approx(1.0)
    assert found[0].known is None


def test_flags_a_sequence_the_snapshot_already_has(tmp_path: Path) -> None:
    reads = [KNOWN_5 + CORE + "TTAGATACCCTTGTAGTCC"] * 50
    path = write_fastq(tmp_path / "reads.fastq", reads)
    # The cap ranks new candidates ahead of known ones, so lift it to inspect the flags.
    found = discover(path, max_reads=100, min_rate=0.5, max_candidates=60)
    known = [item for item in found if item.known]
    assert known and known[0].sequence in (KNOWN_5,)


def test_ignores_sequences_below_the_rate_floor(tmp_path: Path) -> None:
    reads = [NOVEL + CORE] * 5 + ["TTGGCACCTAGCTACGATCG" + CORE] * 95
    path = write_fastq(tmp_path / "reads.fastq", reads)
    found = discover(path, max_reads=100, min_rate=0.5)
    assert all(item.sequence != NOVEL for item in found)


def test_local_primer_is_added_with_provenance(tmp_path: Path, monkeypatch) -> None:
    db = tmp_path / "primers_local.json"
    monkeypatch.setenv(primer_data.LOCAL_DB_ENV, str(db))
    primer_data.load_local.cache_clear()
    primer_data.primers.cache_clear()
    primer_data.by_name.cache_clear()

    entry = primer_data.add_local_primer(
        name="TEST479",
        seq="CAGCMGCYGCNGTAANAC",
        direction="forward",
        position="479-497",
        source="doi:10.1038/s41597-024-04318-5",
        evidence={"runs": 3, "rate": 0.42},
    )
    payload = json.loads(db.read_text())
    assert payload["entries"][-1]["name"] == "TEST479"
    assert entry["legacy"]["source"].startswith("doi:")
    assert entry["legacy"]["evidence"]["rate"] == 0.42

    found = primer_data.get("TEST479")
    assert found is not None and found.position == "479-497"

    with pytest.raises(ValueError):
        primer_data.add_local_primer(name="TEST479", seq="CAGCMGCYGCNGTAANAC")


def test_local_primer_rejects_a_bad_sequence(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setenv(primer_data.LOCAL_DB_ENV, str(tmp_path / "db.json"))
    primer_data.load_local.cache_clear()
    with pytest.raises(ValueError):
        primer_data.add_local_primer(name="BAD", seq="ACGTZ")
