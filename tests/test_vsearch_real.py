"""Real-vsearch regression tests (skipped unless the binary is installed).

These catch what a mocked runner cannot: the exact argv, the FASTA-versus-FASTQ
expectation, and the sintax output parsing. They run on thar (vsearch on PATH) and skip
elsewhere, so CI stays offline.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from ampliconflow import features
from ampliconflow.storage import formats

pytestmark = pytest.mark.skipif(shutil.which("vsearch") is None, reason="vsearch is not installed")

# A 138 bp V4-like 16S fragment, used for reads and as the single reference sequence.
SEQUENCE = (
    "TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGCCTGTTAAGTCAGCTGTGAAATCCCC"
    "GGGCTCAACCCGGGAACTGCAGTTGATACTGGCAGGCTTGA"
)


def _reads(tmp_path: Path, count: int = 20) -> Path:
    path = tmp_path / "reads.fastq"
    with path.open("w", encoding="utf-8") as handle:
        for index in range(count):
            handle.write(f"@read{index}\n{SEQUENCE}\n+\n{'I' * len(SEQUENCE)}\n")
    return path


def _reference(tmp_path: Path) -> Path:
    path = tmp_path / "ref.fasta"
    prefix = "d:Bacteria,p:Testota,c:Testia,o:Testales,f:Testaceae,g:Testgenus"
    path.write_text(f">ref1;tax={prefix}\n{SEQUENCE}\n")
    return path


def test_real_vsearch_end_to_end_assigns_taxonomy(tmp_path: Path) -> None:
    run = features.run_feature_stages(
        {"S1": _reads(tmp_path)},
        tmp_path / "out",
        engine="vsearch",
        taxonomy_ref=_reference(tmp_path),
        min_feature_size=2,
        threads=1,
    )
    expected = ["denoise", "cluster", "taxonomy", "table"]
    # A tree is built too when the aligner and the builder are both on PATH (this test
    # runs where vsearch is, and thar has mafft and fasttree as well).
    if shutil.which("mafft") and shutil.which("fasttree"):
        expected.append("tree")
    assert run.stages == expected
    assert run.features == 1
    # The ranks are clean names, with the sintax bootstrap suffix stripped.
    data = formats.read_table(tmp_path / "out" / "table" / "taxonomy.parquet")
    assert data["domain"] == ["Bacteria"]
    assert data["genus"] == ["Testgenus"]
