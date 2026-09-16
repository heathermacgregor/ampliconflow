"""Tests for the DADA2 backend (no image, no runtime needed)."""

from __future__ import annotations

import pytest

from ampliconflow.engines.dada2 import SCRIPT, Dada2
from ampliconflow.errors import EngineNotAvailable


def test_denoise_argv_mounts_the_out_dir() -> None:
    backend = Dada2(image="ampliconflow-dada2:1.30", runtime="podman", threads=8)
    argv = backend.denoise_argv("/data/run/denoise/samples.tsv", "/data/run/denoise")
    assert argv[:3] == ["podman", "run", "--rm"]
    assert "-v" in argv and "/data/run/denoise:/data/run/denoise" in argv
    assert argv[-3:] == ["/data/run/denoise/samples.tsv", "/data/run/denoise", "8"]
    assert SCRIPT in argv
    assert argv[argv.index("--entrypoint") + 1] == "Rscript"


def test_version_argv_and_parse() -> None:
    calls: list[list[str]] = []

    def runner(argv: list[str]) -> tuple[int, str, str]:
        calls.append(argv)
        return 0, "1.30.0\n", ""

    backend = Dada2(image="ampliconflow-dada2:1.30", runner=runner)
    assert backend.version() == "1.30.0"
    assert calls[0][:3] == ["podman", "run", "--rm"]
    assert calls[0][-1] == "cat(as.character(packageVersion('dada2')))"


def test_digest_argv() -> None:
    backend = Dada2(image="ampliconflow-dada2:1.30")
    assert backend.digest_argv() == [
        "podman",
        "image",
        "inspect",
        "--format",
        "{{.Id}}",
        "ampliconflow-dada2:1.30",
    ]


def test_require_needs_a_runtime() -> None:
    with pytest.raises(EngineNotAvailable):
        Dada2.require(finder=lambda name: None)
    Dada2.require(finder=lambda name: "/usr/bin/podman")


def test_run_feature_stages_dada2_wiring(tmp_path) -> None:
    """The whole dada2 path with a fake runner that writes what the container would."""
    from pathlib import Path

    from ampliconflow import features

    reads = tmp_path / "run1.fastq.gz"
    import gzip

    with gzip.open(reads, "wt") as handle:
        handle.write("@r1\nACGTACGT\n+\nIIIIIIII\n")
    out = tmp_path / "out"

    def runner(argv: list[str]) -> tuple[int, str, str]:
        if argv[-1] == "cat(as.character(packageVersion('dada2')))":
            return 0, "1.30.0\n", ""
        if argv[0] in ("podman", "docker") and "run" in argv:
            out_dir = Path(argv[-2])
            (out_dir / "asvs.fa").write_text(">ASV_1\nACGT\n>ASV_2\nACGA\n")
            (out_dir / "seqtab.tsv").write_text("\ts1\nASV_1\t5\nASV_2\t3\n")
            return 0, "", ""
        return 0, "", ""

    run = features.run_feature_stages(
        {"run1": reads},
        out,
        engine="dada2",
        taxonomy_ref=None,
        table_format="parquet",
        runner=runner,
        finder=lambda name: "/usr/bin/podman",
    )
    assert run.engine == "dada2"
    assert run.engine_version == "1.30.0"
    assert run.features == 2
    assert run.samples == 1
    assert run.reads_mapped == 8
    assert (out / "table" / "counts.parquet").exists()


def test_direct_runtime_skips_the_container(monkeypatch) -> None:
    monkeypatch.setenv("AMPFLOW_DADA2_RSCRIPT", "/envs/dada2/bin/Rscript")
    backend = Dada2(threads=4)
    argv = backend.denoise_argv("/d/samples.tsv", "/d")
    assert argv[0] == "/envs/dada2/bin/Rscript"
    assert "podman" not in argv and "run" not in argv
    assert argv[1] == "-e" and SCRIPT in argv
    assert backend.version_argv() == [
        "/envs/dada2/bin/Rscript",
        "-e",
        "cat(as.character(packageVersion('dada2')))",
    ]
    assert backend.digest() is None


def test_require_accepts_an_existing_rscript(monkeypatch, tmp_path) -> None:
    fake = tmp_path / "Rscript"
    fake.write_text("#!/bin/sh\n")
    monkeypatch.setenv("AMPFLOW_DADA2_RSCRIPT", str(fake))
    Dada2.require(finder=lambda name: None)  # a direct Rscript means no runtime needed


def test_require_needs_runtime_or_rscript(monkeypatch) -> None:
    monkeypatch.delenv("AMPFLOW_DADA2_RSCRIPT", raising=False)
    with pytest.raises(EngineNotAvailable):
        Dada2.require(finder=lambda name: None)


def test_dada2_table_samples_are_named_by_accession(tmp_path) -> None:
    """DADA2's seqtab columns are its filtered file names, not the run accessions.

    Measured on the acceptance run: untranslated, the release carried
    `ERR16746767.filt.fastq.gz` as the run accession, its region and identity were null,
    and the quality gate refused the release at qc_pass_rate 0/2.
    """
    import gzip
    from pathlib import Path

    from ampliconflow import features, table

    reads = tmp_path / "run1.fastq.gz"
    with gzip.open(reads, "wt") as handle:
        handle.write("@r1\nACGTACGT\n+\nIIIIIIII\n")
    out = tmp_path / "out"

    def runner(argv: list[str]) -> tuple[int, str, str]:
        if argv[-1] == "cat(as.character(packageVersion('dada2')))":
            return 0, "1.30.0\n", ""
        if argv[0] in ("podman", "docker") and "run" in argv:
            out_dir = Path(argv[-2])
            (out_dir / "asvs.fa").write_text(">ASV_1\nACGT\n")
            # exactly what the R script writes: the filtered file name as the sample
            (out_dir / "seqtab.tsv").write_text("\trun1.filt.fastq.gz\nASV_1\t5\n")
            return 0, "", ""
        return 0, "", ""

    features.run_feature_stages(
        {"run1": reads},
        out,
        engine="dada2",
        taxonomy_ref=None,
        table_format="parquet",
        runner=runner,
        finder=lambda name: "/usr/bin/podman",
    )

    counts = table.read_count_table(out / "table" / "counts.parquet").counts
    assert list(counts) == ["run1"]


def test_the_engine_validates_its_inputs_and_names_the_file():
    """dada2 words a per-file failure inside its own function, so the checks come first."""
    from ampliconflow.engines.dada2 import SCRIPT

    assert "input file missing:" in SCRIPT
    assert "input file is empty:" in SCRIPT
    assert "input is not FASTQ" in SCRIPT
    assert "no reads passed the filter for:" in SCRIPT
    assert "too few to learn errors" in SCRIPT
    assert "filtered_counts.tsv" in SCRIPT


def test_the_engine_validates_its_inputs_and_names_the_file():
    """dada2 words a per-file failure inside its own function, so the checks come first."""
    from ampliconflow.engines.dada2 import SCRIPT

    assert "input file missing:" in SCRIPT
    assert "input file is empty:" in SCRIPT
    assert "input is not FASTQ" in SCRIPT
    assert "no reads passed the filter for:" in SCRIPT
    assert "too few to learn errors" in SCRIPT
    assert "filtered_counts.tsv" in SCRIPT


def test_the_engine_pins_the_sample_names_it_reports():
    """The table's column names become the release's run keys; R must not invent them."""
    from ampliconflow.engines.dada2 import SCRIPT

    assert "names(filt) <- samples" in SCRIPT
    assert "names(derep) <- samples" in SCRIPT
