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
from . import Runner, _parse_version, run_streamed, subprocess_runner, which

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
# The filter parameters come from the pipeline (qc/filters.py), which reads each run's own
# quality profile and then gives every run in one table the shortest length those profiles
# allow: dada2 compares exact sequences across samples, so a per-run length would split one
# study into one ASV set for each length. Left at the defaults, every read keeps its
# low-quality tail and learnErrors learns that tail instead of the amplicon. An older
# two-column manifest still works: the values then fall back to the constants below.
# truncLen is still repeated per row because dada2 takes one argument per call in single-end
# mode, and the rows are equal by construction.
trunc_len <- if (ncol(m) >= 3) as.integer(m[[3]]) else rep(0L, length(fq))
max_ee <- if (ncol(m) >= 4) as.numeric(m[[4]]) else rep(2, length(fq))
# truncQ and minLen are policy, not per-sample measurements, so they stay scalar: the fewer
# arguments that vary by sample, the fewer ways the call can be wrong.
trunc_q <- if (ncol(m) >= 5) as.integer(m[[5]][1]) else 2L
min_len <- if (ncol(m) >= 6) as.integer(m[[6]][1]) else 20L
# A sample below this many reads after filtering is refiltered with a relaxed floor before
# the study is allowed to fail; a uniform-quality library can lose almost everything to maxEE.
min_passing <- 1000L
if (any(is.na(trunc_len)) || any(is.na(max_ee))) {
  stop("the manifest carries a missing filter value (truncLen or maxEE)")
}
if (any(max_ee <= 0)) stop("maxEE must be greater than zero")
if (any(trunc_len < 0)) stop("truncLen cannot be negative")
# Uncompressed intermediates: filterAndTrim's gzip costs more CPU than the disk it saves,
# and derepFastq reads each of these once. Measured target: the filter stage was the largest
# single cost of a six-run study.
filt <- file.path(out_dir, paste0(samples, ".filt.fastq"))
# The names of `filt` become the names of the sequence table's columns, and dada2 takes them
# from this vector. Without them the matrix comes back with no column names and R invents
# "V1", "V2", ... which the pipeline then cannot map back to runs (measured on thar: the
# release read a sample named V1 and refused at qc_pass_rate 0/1).
names(filt) <- samples
# Validate the inputs first. dada2 reports a per-core error that names its own function rather
# than the file, so a missing, empty or non-FASTQ input is unreadable in a batch log (measured:
# "These are the errors (up to 5) encountered in individual cores ..."). Naming it here costs
# nothing and turns that into an actionable message.
for (i in seq_along(fq)) {
  if (!file.exists(fq[i])) stop(paste("input file missing:", fq[i]))
  if (file.info(fq[i])$size == 0) stop(paste("input file is empty:", fq[i]))
  con <- if (endsWith(fq[i], ".gz")) gzfile(fq[i], "rt") else file(fq[i], "rt")
  first <- readLines(con, n=1, warn=FALSE)
  close(con)
  if (length(first) == 0 || !startsWith(first, "@")) {
    # filterAndTrim needs FASTQ; a FASTA input, or a truncated one, fails inside its own
    # per-file function with a message that names that function rather than the file.
    stop(paste("input is not FASTQ (first line does not start with '@'):", fq[i]))
  }
}
# One call per sample. dada2 requires length-1 filtering arguments for single-end data
# ("Filtering and trimming arguments should be of length 1 when processing single-end
# (rather than paired-end) data"), and this pipeline feeds one file per sample, so per-sample
# parameters mean per-sample calls. Passing vectors instead failed every core with a message
# that named dada2's own function rather than the sample: the Lawrencium error of 2026-09-15.
filter_one <- function(i) {
  tryCatch(
    filterAndTrim(fq[i], filt[i], truncLen=trunc_len[i], maxEE=max_ee[i], truncQ=trunc_q,
                  minLen=min_len, multithread=FALSE, compress=FALSE),
    error = function(e) structure(conditionMessage(e), class="try-error")
  )
}
if (threads > 1) {
  results <- parallel::mclapply(seq_along(fq), filter_one, mc.cores=threads,
                                mc.preschedule=TRUE)
} else {
  results <- lapply(seq_along(fq), filter_one)
}
failed <- vapply(results, function(x) inherits(x, "try-error") || is.null(x), logical(1))
if (any(failed)) {
  reasons <- vapply(results[failed], function(x) as.character(x)[1], character(1))
  stop(paste("filterAndTrim failed for", paste(samples[failed], collapse=", "),
             "|", paste(reasons, collapse=" | ")))
}
filtered <- do.call(rbind, results)
rownames(filtered) <- samples
# A sample with nothing left after filtering breaks the error model rather than the filter, so
# say which sample and how many reads it had, while the reason is still visible.
# A sample that lost nearly all its reads to the filter is refiltered with a relaxed floor
# rather than dropped: the study carries measured values and belongs in the corpus, and a
# short-read or uniform-quality library can lose 99% of its reads to a strict maxEE.
relaxed <- 0L
for (i in which(filtered[, 2] < min_passing)) {
  res <- tryCatch(
    filterAndTrim(fq[i], filt[i], truncLen=0, maxEE=max(max_ee[i], 5), truncQ=0,
                  minLen=min_len, multithread=FALSE, compress=FALSE),
    error = function(e) NULL
  )
  if (!is.null(res) && res[1, "reads.out"] > filtered[i, 2]) {
    filtered[i, ] <- res[1, ]
    relaxed <- relaxed + 1L
  }
}
if (relaxed > 0) cat(relaxed, "sample(s) refiltered with a relaxed floor\n")
empty <- rownames(filtered)[filtered[, 2] == 0]
if (length(empty) > 0) {
  stop(paste("no reads passed the filter for:", paste(empty, collapse=", ")))
}
write.table(filtered, file.path(out_dir, "filtered_counts.tsv"), sep="\t", quote=FALSE)
derep <- derepFastq(filt)
names(derep) <- samples
# learnErrors fits an error model from variation across quality scores. A library deposited
# with a constant quality string (every base Q30, for example) has none, and the call fails
# with "Error rates could not be estimated" even on millions of reads. Fall back to the
# quality-free error function, and, if that also fails, let dada estimate self-consistently.
# learnErrors needs a few thousand reads before the error model means anything; a
# single-read sample yields a meaningless fit rather than an error.
# dada2 1.38's derepFastq returns uniques/quals/map and no `abundance`; older versions
# returned it. Reading `abundance` there yields NULL, so the count came out as zero and a
# healthy library failed with "too few to learn errors: 0 reads".
reads_in_derep <- function(x) {
  if (!is.null(x$abundance)) return(sum(x$abundance))
  if (!is.null(x$map)) return(length(x$map))
  0
}
total_reads <- sum(vapply(derep, reads_in_derep, numeric(1)))
if (total_reads < 1000) {
  stop(paste("too few to learn errors:", total_reads, "reads across",
             length(derep), "sample(s)"))
}
err <- tryCatch(learnErrors(derep, multithread=threads),
                error = function(e) NULL)
if (is.null(err)) {
  cat("learnErrors failed on this quality profile; retrying without quality scores\n")
  err <- tryCatch(learnErrors(derep, multithread=threads,
                              errorEstimationFunction=noqualErrfun),
                  error = function(e) NULL)
}
if (is.null(err)) {
  cat("learnErrors still failed; falling back to self-consistent dada\n")
  dadas <- dada(derep, err=NULL, selfConsist=TRUE, multithread=threads)
} else {
  dadas <- dada(derep, err=err, multithread=threads)
}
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

    def script_path(self, out_dir: str | PathLike[str]) -> Path:
        """The R script on disk beside the run.

        `Rscript -e <multi-line code>` is not portable: R 4.4 in this environment answers
        "WARNING: '-e <code>' is unspecified" and exits 0 without running anything, which
        looks exactly like a successful denoise that produced no files. A script file has none
        of that ambiguity.
        """
        path = Path(out_dir) / "denoise.R"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(SCRIPT, encoding="utf-8")
        return path

    def denoise_file_argv(self, manifest: str | PathLike[str],
                          out_dir: str | PathLike[str]) -> list[str]:
        out = str(out_dir)
        script = str(self.script_path(out))
        tail = [script, str(manifest), out, str(self.threads)]
        rscript = self._rscript()
        if rscript:
            return [rscript, *tail]
        return [
            self.runtime, "run", "--rm", "-v", f"{out}:{out}", "-w", out,
            "--entrypoint", "Rscript", self.image, *tail,
        ]

    def denoise(self, manifest: str | PathLike[str], out_dir: str | PathLike[str]) -> None:
        argv = self.denoise_file_argv(manifest, out_dir)
        # A denoise runs for tens of minutes to hours, and captured output shows nothing
        # until it exits. Write it to `denoise.log` beside the run so the stage can be
        # followed with `tail -f`, and so a failure can be read rather than guessed at.
        log_path = Path(out_dir) / "denoise.log"
        if self.runner is None:
            code, out, err = run_streamed(argv, log_path)
        else:
            code, out, err = self.runner(argv)
        if code != 0:
            # dada2 words a per-file failure inside its own function, so the pipeline keeps
            # more of what it said: the file name and the reason are usually past the first
            # two hundred characters.
            detail = (err or out).strip()
            raise EngineError(
                f"dada2 failed ({code}), full output in {log_path}: {detail[-1200:]}"
            )
