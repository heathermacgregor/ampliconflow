"""The vsearch backend: the whole P1.5 path as one binary (docs/engines-plan.md).

vsearch dereplicates reads, clusters them (UNOISE3 for ASVs, or identity for OTUs), maps
reads to features, and assigns taxonomy with sintax. This module only builds the commands
and runs them through an injected runner, so the CI tests never need the binary installed.
"""

from __future__ import annotations

from dataclasses import dataclass
from os import PathLike

from ..errors import EngineError
from . import Runner, subprocess_runner


# The SINTAX bootstrap seed. Fixed, because the value is reported in the release and has to be
# reproducible; vsearch's 0 means "use random data source".
DEFAULT_SINTAX_SEED = 42


@dataclass
class Vsearch:
    """The vsearch binary behind a runner, so tests inject a fake."""

    binary: str = "vsearch"
    runner: Runner | None = None
    threads: int = 2

    def _run(self, args: list[str]) -> None:
        code, out, err = (self.runner or subprocess_runner)([self.binary, *args])
        if code != 0:
            raise EngineError(f"vsearch failed ({code}): {(err or out).strip()[:200]}")

    # -- command builders: pure, so tests assert the argv ------------------------

    def dereplicate_argv(self, reads: str | PathLike[str], out: str | PathLike[str]) -> list[str]:
        return [
            "--derep_fulllength",
            str(reads),
            "--output",
            str(out),
            "--sizeout",
            "--fasta_width",
            "0",
        ]

    def unoise_argv(
        self, uniques: str | PathLike[str], out: str | PathLike[str], *, min_size: int = 8
    ) -> list[str]:
        return [
            "--cluster_unoise",
            str(uniques),
            "--sizein",
            "--minsize",
            str(min_size),
            "--centroids",
            str(out),
            "--threads",
            str(self.threads),
        ]

    def cluster_argv(
        self, uniques: str | PathLike[str], out: str | PathLike[str], *, identity: float = 0.97
    ) -> list[str]:
        return [
            "--cluster_size",
            str(uniques),
            "--id",
            f"{identity:.2f}",
            "--sizein",
            "--centroids",
            str(out),
            "--threads",
            str(self.threads),
        ]

    def map_argv(
        self,
        reads: str | PathLike[str],
        features: str | PathLike[str],
        out_uc: str | PathLike[str],
        *,
        identity: float = 0.97,
    ) -> list[str]:
        return [
            "--usearch_global",
            str(reads),
            "--db",
            str(features),
            "--id",
            f"{identity:.2f}",
            "--uc",
            str(out_uc),
            "--strand",
            "plus",
            "--threads",
            str(self.threads),
        ]

    def sintax_argv(
        self,
        features: str | PathLike[str],
        reference: str | PathLike[str],
        out: str | PathLike[str],
        *,
        cutoff: float = 0.8,
        randseed: int = DEFAULT_SINTAX_SEED,
    ) -> list[str]:
        return [
            "--sintax",
            str(features),
            "--db",
            str(reference),
            "--tabbedout",
            str(out),
            "--sintax_cutoff",
            f"{cutoff:.2f}",
            # The per-rank bootstrap is stochastic without a seed (measured: the same query
            # scored 0.24 to 0.30 for one rank across runs), and a release that states a
            # confidence should state one a rerun reproduces.
            "--randseed",
            str(randseed),
            "--strand",
            "both",
            "--threads",
            str(self.threads),
        ]

    def uchime_denovo_argv(
        self,
        features: str | PathLike[str],
        nonchimeras: str | PathLike[str],
        chimeras: str | PathLike[str],
    ) -> list[str]:
        return [
            "--uchime3_denovo",
            str(features),
            "--nonchimeras",
            str(nonchimeras),
            "--chimeras",
            str(chimeras),
            "--threads",
            str(self.threads),
        ]

    def uchime_ref_argv(
        self,
        features: str | PathLike[str],
        reference: str | PathLike[str],
        nonchimeras: str | PathLike[str],
        chimeras: str | PathLike[str],
    ) -> list[str]:
        return [
            "--uchime_ref",
            str(features),
            "--db",
            str(reference),
            "--nonchimeras",
            str(nonchimeras),
            "--chimeras",
            str(chimeras),
            "--strand",
            "plus",
            "--threads",
            str(self.threads),
        ]

    # -- run wrappers ------------------------------------------------------------

    def dereplicate(self, reads: str | PathLike[str], out: str | PathLike[str]) -> None:
        self._run(self.dereplicate_argv(reads, out))

    def unoise(
        self, uniques: str | PathLike[str], out: str | PathLike[str], *, min_size: int = 8
    ) -> None:
        self._run(self.unoise_argv(uniques, out, min_size=min_size))

    def cluster(
        self, uniques: str | PathLike[str], out: str | PathLike[str], *, identity: float = 0.97
    ) -> None:
        self._run(self.cluster_argv(uniques, out, identity=identity))

    def map_reads(
        self,
        reads: str | PathLike[str],
        features: str | PathLike[str],
        out_uc: str | PathLike[str],
        *,
        identity: float = 0.97,
    ) -> None:
        self._run(self.map_argv(reads, features, out_uc, identity=identity))

    def taxonomy(
        self,
        features: str | PathLike[str],
        reference: str | PathLike[str],
        out: str | PathLike[str],
        *,
        cutoff: float = 0.8,
        randseed: int = DEFAULT_SINTAX_SEED,
    ) -> None:
        self._run(self.sintax_argv(features, reference, out, cutoff=cutoff, randseed=randseed))

    def uchime_denovo(
        self,
        features: str | PathLike[str],
        nonchimeras: str | PathLike[str],
        chimeras: str | PathLike[str],
    ) -> None:
        self._run(self.uchime_denovo_argv(features, nonchimeras, chimeras))

    def uchime_ref(
        self,
        features: str | PathLike[str],
        reference: str | PathLike[str],
        nonchimeras: str | PathLike[str],
        chimeras: str | PathLike[str],
    ) -> None:
        self._run(self.uchime_ref_argv(features, reference, nonchimeras, chimeras))
