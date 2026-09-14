"""The DADA2 ASV backend: denoise -> table in one container (docs/dada2-plan.md).

DADA2 is R, wrapped in a container so the Python core stays small. This module only
builds the container command and runs it through an injected runner, so the CI tests
never need the image.

The ASV path is not the vsearch stage shape. DADA2's per-sample chain
(`filterAndTrim -> derepFastq -> learnErrors -> dada`) plus `makeSequenceTable` and
`removeBimeraDenovo` produce the denoised ASVs and the count table in one go; there is
no separate cluster step and no per-sample map-back. So the backend owns the whole path
and hands back `asvs.fa` and `seqtab.tsv`, which `features` turns into the contract
table.

Single-end by design: the pipeline feeds merged or trimmed reads, one file per sample.
Paired denoising (`mergePairs`) is a later option if the read source is unmerged pairs.
"""

from __future__ import annotations

from dataclasses import dataclass
from os import PathLike
from pathlib import Path

from ..errors import EngineError, EngineNotAvailable
from . import Runner, _parse_version, subprocess_runner, which

DEFAULT_IMAGE = "ampliconflow-dada2:latest"

# Run inside the image. Args: the sample manifest (name<TAB>reads path), the out dir,
# the thread count. Writes `asvs.fa` and `seqtab.tsv` (features x samples) to the out dir.
SCRIPT = r"""
suppressMessages(library(dada2))
a <- commandArgs(trailingOnly=TRUE)
manifest <- a[[1]]; out_dir <- a[[2]]; threads <- as.integer(a[[3]])
m <- read.delim(manifest, header=FALSE, stringsAsFactors=FALSE)
samples <- m[[1]]; fq <- m[[2]]
filt <- file.path(out_dir, paste0(samples, ".filt.fastq.gz"))
filterAndTrim(fq, filt, multithread=threads, compress=TRUE)
derep <- derepFastq(filt)
err <- learnErrors(derep, multithread=threads)
dadas <- dada(derep, err=err, multithread=threads)
seqtab <- makeSequenceTable(dadas)
seqtab <- removeBimeraDenovo(seqtab, method="consensus", multithread=threads)
seqs <- colnames(seqtab)
con <- file(file.path(out_dir, "asvs.fa"), "w")
for (i in seq_along(seqs)) writeLines(sprintf(">ASV_%d\n%s", i, seqs[i]), con)
close(con)
tab <- t(seqtab)
rownames(tab) <- paste0("ASV_", seq_along(seqs))
write.table(tab, file.path(out_dir, "seqtab.tsv"), sep="\t", quote=FALSE, col.names=NA)
"""


@dataclass
class Dada2:
    """The DADA2 container behind a runner, so tests inject a fake."""

    image: str = DEFAULT_IMAGE
    runtime: str = "podman"
    runner: Runner | None = None
    threads: int = 2

    @staticmethod
    def require(*, finder=which) -> None:
        """Raise unless a container runtime exists; the image is checked at run time."""
        if finder("podman") is None and finder("docker") is None:
            raise EngineNotAvailable(
                "dada2 needs a container runtime (podman or docker); build the "
                "ampliconflow-dada2 image, or run with --engine vsearch"
            )

    # -- command builders: pure, so tests assert the argv ------------------------

    def version_argv(self) -> list[str]:
        return [
            self.runtime,
            "run",
            "--rm",
            "--entrypoint",
            "Rscript",
            self.image,
            "-e",
            "cat(as.character(packageVersion('dada2')))",
        ]

    def digest_argv(self) -> list[str]:
        return [
            self.runtime,
            "image",
            "inspect",
            "--format",
            "{{.Id}}",
            self.image,
        ]

    def denoise_argv(self, manifest: str | PathLike[str], out_dir: str | PathLike[str]) -> list[str]:
        out = str(out_dir)
        return [
            self.runtime,
            "run",
            "--rm",
            "-v",
            f"{out}:{out}",
            "-w",
            out,
            "--entrypoint",
            "Rscript",
            self.image,
            "-e",
            SCRIPT,
            "--args",
            str(manifest),
            out,
            str(self.threads),
        ]

    # -- run wrappers ------------------------------------------------------------

    def _capture(self, args: list[str]) -> str | None:
        code, out, err = (self.runner or subprocess_runner)(args)
        return out.strip() if code == 0 and out else None

    def version(self) -> str | None:
        text = self._capture(self.version_argv())
        return _parse_version("dada2", text, "") if text else None

    def digest(self) -> str | None:
        return self._capture(self.digest_argv())

    def denoise(self, manifest: str | PathLike[str], out_dir: str | PathLike[str]) -> None:
        code, out, err = (self.runner or subprocess_runner)(self.denoise_argv(manifest, out_dir))
        if code != 0:
            raise EngineError(f"dada2 failed ({code}): {(err or out).strip()[:200]}")
