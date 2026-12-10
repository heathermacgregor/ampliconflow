"""Tests for the engine interface and the vsearch backend (no binary needed)."""

from __future__ import annotations

import pytest

from ampliconflow import engines
from ampliconflow.engines.vsearch import Vsearch
from ampliconflow.errors import EngineError, EngineNotAvailable


def test_available_uses_the_finder() -> None:
    def finder(name: str) -> str | None:
        return "/usr/bin/" + name if name == "vsearch" else None

    assert engines.available(finder=finder) == {
        "vsearch": True,
        "cutadapt": False,
        "dada2": False,
    }


def test_version_returns_the_token() -> None:
    calls: list[list[str]] = []

    def runner(argv: list[str]) -> tuple[int, str, str]:
        calls.append(argv)
        return 0, "vsearch v2.28.1_linux_x86_64\n", ""

    found = engines.version("vsearch", runner=runner, finder=lambda name: "/usr/bin/vsearch")
    assert found == "2.28.1"
    assert calls == [["vsearch", "--version"]]


def test_version_ignores_the_citation_in_stdout() -> None:
    """The real vsearch case: the banner is on stderr, the citation on stdout."""

    def runner(argv: list[str]) -> tuple[int, str, str]:
        return (
            0,
            "Rognes T, Flouri T, Nichols B, Quince C, Mahe F (2016)\n"
            "VSEARCH: a versatile open source tool for metagenomics\n",
            "vsearch v2.28.1_linux_x86_64, 995.4GB RAM, 64 cores\n"
            "https://github.com/torognes/vsearch\n",
        )

    found = engines.version("vsearch", runner=runner, finder=lambda name: "/usr/bin/vsearch")
    assert found == "2.28.1"


def test_version_reads_a_bare_version() -> None:
    """cutadapt prints the number alone; the fallback still finds it."""

    def runner(argv: list[str]) -> tuple[int, str, str]:
        return 0, "4.6\n", ""

    assert (
        engines.version("cutadapt", runner=runner, finder=lambda name: "/usr/bin/cutadapt") == "4.6"
    )


def test_version_is_none_when_missing() -> None:
    assert engines.version("vsearch", finder=lambda name: None) is None


def test_require_raises_when_missing() -> None:
    with pytest.raises(EngineNotAvailable):
        engines.require("vsearch", finder=lambda name: None)


def test_require_passes_when_present() -> None:
    engines.require("vsearch", finder=lambda name: "/usr/bin/vsearch")


def test_require_rejects_an_unknown_engine() -> None:
    with pytest.raises(EngineNotAvailable):
        engines.require("nope")


def test_vsearch_command_builders() -> None:
    vsearch = Vsearch(threads=4)
    assert vsearch.dereplicate_argv("reads.fa", "uniques.fa") == [
        "--derep_fulllength",
        "reads.fa",
        "--output",
        "uniques.fa",
        "--sizeout",
        "--fasta_width",
        "0",
    ]
    assert vsearch.unoise_argv("uniques.fa", "zotus.fa", min_size=8) == [
        "--cluster_unoise",
        "uniques.fa",
        "--sizein",
        "--minsize",
        "8",
        "--centroids",
        "zotus.fa",
        "--threads",
        "4",
    ]
    assert vsearch.cluster_argv("uniques.fa", "otus.fa", identity=0.97) == [
        "--cluster_size",
        "uniques.fa",
        "--id",
        "0.97",
        "--sizein",
        "--centroids",
        "otus.fa",
        "--threads",
        "4",
    ]
    assert vsearch.map_argv("reads.fa", "zotus.fa", "map.uc", identity=0.97) == [
        "--usearch_global",
        "reads.fa",
        "--db",
        "zotus.fa",
        "--id",
        "0.97",
        "--uc",
        "map.uc",
        "--strand",
        "plus",
        "--threads",
        "4",
    ]
    assert vsearch.sintax_argv("zotus.fa", "ref.udb", "tax.tsv") == [
        "--sintax",
        "zotus.fa",
        "--db",
        "ref.udb",
        "--tabbedout",
        "tax.tsv",
        "--sintax_cutoff",
        "0.80",
        "--randseed",
        "42",
        "--strand",
        "both",
        "--threads",
        "4",
    ]


def test_vsearch_runs_through_the_injected_runner() -> None:
    calls: list[list[str]] = []

    def runner(argv: list[str]) -> tuple[int, str, str]:
        calls.append(argv)
        return 0, "", ""

    Vsearch(runner=runner).dereplicate("reads.fa", "uniques.fa")
    # The binary appears exactly once, and only because _run prepends it.
    assert calls[0] == [
        "vsearch",
        "--derep_fulllength",
        "reads.fa",
        "--output",
        "uniques.fa",
        "--sizeout",
        "--fasta_width",
        "0",
    ]


def test_vsearch_failure_raises_engine_error() -> None:
    def runner(argv: list[str]) -> tuple[int, str, str]:
        return 1, "", "Fatal error: bad input"

    with pytest.raises(EngineError):
        Vsearch(runner=runner).dereplicate("reads.fa", "uniques.fa")


def test_a_long_engine_call_is_written_to_a_log(tmp_path):
    """A captured pipe shows nothing for an hour; the log must show each line as it runs."""
    from ampliconflow.engines import run_streamed

    log = tmp_path / "denoise.log"
    code, out, err = run_streamed(
        ["bash", "-c", "echo learnErrors; echo 'step 1' >&2; sleep 0.05; echo denoised; exit 3"],
        log,
    )

    assert code == 3
    assert err == ""
    text = log.read_text()
    assert "learnErrors" in text and "step 1" in text and "denoised" in text
    assert "# exit 3" in text
    assert "learnErrors" in out
