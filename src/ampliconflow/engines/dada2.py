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

import os
from dataclasses import dataclass
from os import PathLike
from pathlib import Path

from ..errors import EngineError, EngineNotAvailable
from . import Runner, _parse_version, subprocess_runner, which

DEFAULT_IMAGE = "ampliconflow-dada2:latest"
# When set, call this Rscript directly instead of a container runtime. The cluster
# norm: rootless podman on thar has no usable subuid/subgid range, so an env with
# dada2 installed (mamba create -n dada2 -c conda-forge -c bioconda bioconductor-dada2)
# is the practical engine. Config-over-env, like the rest of the pipeline.
RSCRIPT_ENV = "AMPFLOW_DADA2_RSCRIPT"

# Run inside the image. Args: the sample manifest (name<TAB>reads path), the out dir,
# the thread count. Writes `asvs.fa` and `seqtab.tsv` (features x samples) to the out dir.
SCRIPT = r"""
suppressMessages(library(dada2))
a <- commandArgs(trailingOnly=TRUE)
a <- a[a != "--args"]
if (length(a) < 3) stop("usage: <manifest> <out_dir> <threads>")
manifest <- a[[1]]; out_dir <- a[[2]]; threads <- as.integer(a[[3]])
if (is.na(threads)) stop("threads must be an integer")
if (!file.exists(manifest)) stop(paste("manifest not found:", manifest))
m <- read.delim(manifest, header=FALSE, stringsAsFactors=FALSE)
samples <- m[[1]]; fq <- m[[2]]
# The filter parameters come per sample from the pipeline (qc/filters.py), which reads each
# run's own quality profile. Left at the defaults, every read keeps its low-quality tail and
# learnErrors learns that tail instead of the amplicon. An older two-column manifest still
# works: the values then fall back to the same constants the pipeline would have chosen.
trunc_len <- if (ncol(m) >= 3) as.integer(m[[3]]) else rep(0L, length(fq))
max_ee <- if (ncol(m) >= 4) as.numeric(m[[4]]) else rep(2, length(fq))
trunc_q <- if (ncol(m) >= 5) as.integer(m[[5]]) else rep(2L, length(fq))
min_len <- if (ncol(m) >= 6) as.integer(m[[6]]) else rep(20L, length(fq))
filt <- file.path(out_dir, paste0(samples, ".filt.fastq.gz"))
filterAndTrim(fq, filt, truncLen=trunc_len, maxEE=max_ee, truncQ=trunc_q, minLen=min_len,
              multithread=threads, compress=TRUE)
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
    rscript: str | None = None
    runner: Runner | None = None
    threads: int = 2

    def _rscript(self) -> str | None:
        """The direct Rscript path, from the field or the env, or None for a container."""
        return self.rscript or os.environ.get(RSCRIPT_ENV) or None

    @staticmethod
    def require(*, finder=which) -> None:
        """Raise unless an engine is reachable: a direct Rscript, or a container runtime."""
        rscript = os.environ.get(RSCRIPT_ENV)
        if rscript:
            if not Path(rscript).exists() and finder(rscript) is None:
                raise EngineNotAvailable(f"dada2 Rscript not found at {rscript}")
            return
        if finder("podman") is None and finder("docker") is None:
            raise EngineNotAvailable(
                "dada2 needs a container runtime (podman or docker), or "
                f"{RSCRIPT_ENV} pointing at an Rscript with dada2 installed; "
                "or run with --engine vsearch"
            )

    # -- command builders: pure, so tests assert the argv ------------------------

    def version_argv(self) -> list[str]:
        probe = "cat(as.character(packageVersion('dada2')))"
        rscript = self._rscript()
        if rscript:
            return [rscript, "-e", probe]
        return [self.runtime, "run", "--rm", "--entrypoint", "Rscript", self.image, "-e", probe]

    def digest_argv(self) -> list[str]:
        return [
            self.runtime,
            "image",
            "inspect",
            "--format",
            "{{.Id}}",
            self.image,
        ]

    def denoise_argv(
        self, manifest: str | PathLike[str], out_dir: str | PathLike[str]
    ) -> list[str]:
        out = str(out_dir)
        tail = ["-e", SCRIPT, "--args", str(manifest), out, str(self.threads)]
        rscript = self._rscript()
        if rscript:
            return [rscript, *tail]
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
            *tail,
        ]

    # -- run wrappers ------------------------------------------------------------

    def _capture(self, args: list[str]) -> str | None:
        code, out, err = (self.runner or subprocess_runner)(args)
        return out.strip() if code == 0 and out else None

    def version(self) -> str | None:
        text = self._capture(self.version_argv())
        return _parse_version("dada2", text, "") if text else None

    def digest(self) -> str | None:
        if self._rscript():
            return None
        return self._capture(self.digest_argv())

    def denoise(self, manifest: str | PathLike[str], out_dir: str | PathLike[str]) -> None:
        code, out, err = (self.runner or subprocess_runner)(self.denoise_argv(manifest, out_dir))
        if code != 0:
            raise EngineError(f"dada2 failed ({code}): {(err or out).strip()[:200]}")
