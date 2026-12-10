"""Call R for the ordinations and tests that should not be reimplemented.

The rule in `docs/manual/analysis.md`, under the statistical scope: implement what is short,
exactly specifiable and testable by hand; call R for what carries a curated implementation and
a citation that expects it. This module is the calling side.

Contract with the R script:

- Python writes plain TSV files into a temporary directory: a square distance matrix with a
  header row and a row-name column, and a sample-by-factor table.
- R reads them, runs the method, and writes either a flat key/value TSV or a matrix TSV.
- Python parses those, and records the R version and the package version in the result.

Plain TSV rather than JSON on purpose: jsonlite is one more package to install, and a
missing package should not be the reason an analysis cannot run.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Sequence

from .analysis import AnalysisResult, DEFAULT_PERMUTATIONS

# IndVal below this is a weak association, not an indicator.
INDVAL_MIN_STATISTIC = 0.5

NMDS_SCRIPT = r"""
suppressPackageStartupMessages(library(vegan))
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
d <- as.dist(as.matrix(read.delim(file.path(dir, "distance.tsv"), row.names = 1,
                                  check.names = FALSE)))
seed <- as.integer(args[2])
k <- as.integer(args[3])
trymax <- as.integer(args[4])
set.seed(seed)
fit <- metaMDS(d, k = k, trymax = trymax, autotransform = FALSE, trace = 0)
out <- file.path(dir, "result.tsv")
cat("stress\t", format(fit$stress, digits = 10), "\n", sep = "", file = out)
cat("converged\t", fit$converged, "\n", sep = "", append = TRUE, file = out)
cat("iterations\t", fit$tries, "\n", sep = "", append = TRUE, file = out)
cat("points\t", file.path(dir, "points.tsv"), "\n", sep = "", append = TRUE, file = out)
write.table(fit$points, file.path(dir, "points.tsv"), sep = "\t", quote = FALSE)
cat("vegan_version\t", as.character(packageVersion("vegan")), "\n", sep = "",
    append = TRUE, file = out)
cat("r_version\t", R.version.string, "\n", sep = "", append = TRUE, file = out)
"""

DBRDA_SCRIPT = r"""
suppressPackageStartupMessages(library(vegan))
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
permutations <- as.integer(args[2])
seed <- as.integer(args[3])
d <- as.dist(as.matrix(read.delim(file.path(dir, "distance.tsv"), row.names = 1,
                                  check.names = FALSE)))
dat <- read.delim(file.path(dir, "design.tsv"), row.names = 1, check.names = FALSE)
dat[] <- lapply(dat, as.factor)
set.seed(seed)
formula <- as.formula(paste("d ~", paste(colnames(dat), collapse = " + ")))
model <- dbrda(formula, data = dat)
set.seed(seed)
anova_result <- anova(model, permutations = permutations, by = "margin")
adjusted <- RsquareAdj(model)
out <- file.path(dir, "result.tsv")
cat("r2\t", format(model$CCA$tot.chi / model$tot.chi, digits = 10), "\n", sep = "",
    file = out)
cat("r2_adjusted\t", format(adjusted$adj.r.squared, digits = 10), "\n", sep = "",
    append = TRUE, file = out)
cat("vegan_version\t", as.character(packageVersion("vegan")), "\n", sep = "",
    append = TRUE, file = out)
cat("r_version\t", R.version.string, "\n", sep = "", append = TRUE, file = out)
terms <- rownames(anova_result)
stats <- anova_result
cat("term\tDf\tSumOfSqs\tF\tPr(>F)\n", sep = "", file = file.path(dir, "terms.tsv"))
write.table(data.frame(term = terms, stats, check.names = FALSE),
            file.path(dir, "terms.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
"""

PERMANOVA_SCRIPT = r"""
suppressPackageStartupMessages(library(vegan))
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
permutations <- as.integer(args[2])
seed <- as.integer(args[3])
d <- as.dist(as.matrix(read.delim(file.path(dir, "distance.tsv"), row.names = 1,
                                  check.names = FALSE)))
dat <- read.delim(file.path(dir, "design.tsv"), row.names = 1, check.names = FALSE)
dat[] <- lapply(dat, as.factor)
set.seed(seed)
formula <- as.formula(paste("d ~", paste(colnames(dat), collapse = " + ")))
model <- adonis2(formula, data = dat, permutations = permutations, by = "margin")
out <- file.path(dir, "terms.tsv")
write.table(data.frame(term = rownames(model), model, check.names = FALSE), out,
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("vegan_version\t", as.character(packageVersion("vegan")), "\n", sep = "",
    file = file.path(dir, "result.tsv"))
"""


def _rscript() -> str | None:
    """The Rscript to use, preferring the rstats environment when it exists."""
    candidates = [
        Path.home() / "miniconda3" / "envs" / "rstats" / "bin" / "Rscript",
        Path.home() / "miniconda3" / "envs" / "dada2" / "bin" / "Rscript",
    ]
    for candidate in candidates:
        if candidate.is_file():
            return str(candidate)
    return shutil.which("Rscript")


def _write_inputs(directory: Path, distances, names: Sequence[str],
                  design: dict[str, Sequence[Any]] | None) -> None:
    with (directory / "distance.tsv").open("w", encoding="utf-8") as handle:
        handle.write("sample\t" + "\t".join(names) + "\n")
        for name, row in zip(names, distances):
            handle.write(name + "\t" + "\t".join(f"{float(value):.10g}" for value in row) + "\n")
    if design is not None:
        columns = list(design)
        with (directory / "design.tsv").open("w", encoding="utf-8") as handle:
            handle.write("sample\t" + "\t".join(columns) + "\n")
            for index, name in enumerate(names):
                values = [str(design[column][index]) for column in columns]
                handle.write(name + "\t" + "\t".join(values) + "\n")


def _run(script: str, arguments: list[str], directory: Path) -> tuple[int, str, str]:
    rscript = _rscript()
    if rscript is None:
        raise RuntimeError("Rscript not found; R-backed statistics are unavailable")
    path = directory / "script.R"
    path.write_text(script, encoding="utf-8")
    completed = subprocess.run([rscript, str(path), *arguments], capture_output=True, text=True)
    return completed.returncode, completed.stdout, completed.stderr


def _read_key_values(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    if not path.is_file():
        return values
    for line in path.read_text(encoding="utf-8").splitlines():
        if "\t" not in line:
            continue
        key, value = line.split("\t", 1)
        values[key.strip()] = value.strip()
    return values


def nmds(distances, names: Sequence[str], *, dimensions: int = 2, trymax: int = 20,
         seed: int = 1) -> AnalysisResult:
    """Non-metric multidimensional scaling through vegan::metaMDS."""
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        _write_inputs(directory, distances, names, None)
        code, _, error = _run(NMDS_SCRIPT, [str(directory), str(seed), str(dimensions),
                                            str(trymax)], directory)
        if code != 0:
            return AnalysisResult("nmds", "not_run", f"R failed: {error.strip()[:300]}",
                                  params={"seed": seed, "dimensions": dimensions})
        values = _read_key_values(directory / "result.tsv")
        points: list[list[float]] = []
        points_path = directory / "points.tsv"
        if points_path.is_file():
            for line in points_path.read_text(encoding="utf-8").splitlines()[1:]:
                parts = line.split("\t")
                if len(parts) > 1:
                    points.append([round(float(value), 6) for value in parts[1:]])
        stress = float(values.get("stress", "nan"))
        return AnalysisResult(
            "nmds",
            "ok",
            values={"stress": round(stress, 6), "points": points,
                    "converged": values.get("converged") == "TRUE",
                    "tries": values.get("iterations")},
            params={"seed": seed, "dimensions": dimensions, "trymax": trymax,
                    "engine": "vegan::metaMDS",
                    "vegan": values.get("vegan_version"), "r": values.get("r_version")},
        )


def db_rda(distances, names: Sequence[str], design: dict[str, Sequence[Any]], *,
           permutations: int = DEFAULT_PERMUTATIONS, seed: int = 1) -> AnalysisResult:
    """Distance-based RDA with marginal terms, through vegan::dbrda."""
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        _write_inputs(directory, distances, names, design)
        code, _, error = _run(DBRDA_SCRIPT, [str(directory), str(permutations), str(seed)],
                              directory)
        if code != 0:
            return AnalysisResult("db_rda", "not_run", f"R failed: {error.strip()[:300]}",
                                  params={"seed": seed, "permutations": permutations})
        values = _read_key_values(directory / "result.tsv")
        terms = []
        terms_path = directory / "terms.tsv"
        if terms_path.is_file():
            lines = terms_path.read_text(encoding="utf-8").splitlines()
            header = lines[0].split("\t")
            for line in lines[1:]:
                parts = line.split("\t")
                if len(parts) != len(header):
                    continue
                row = dict(zip(header, parts))
                terms.append({
                    "term": row.get("term"),
                    "df": row.get("Df"),
                    "ss": row.get("SumOfSqs"),
                    "f": row.get("F"),
                    "p": row.get("Pr(>F)"),
                })
        return AnalysisResult(
            "db_rda",
            "ok",
            values={"r2": values.get("r2"), "r2_adjusted": values.get("r2_adjusted"),
                    "terms": terms},
            params={"seed": seed, "permutations": permutations, "model": "marginal",
                    "engine": "vegan::dbrda", "vegan": values.get("vegan_version"),
                    "r": values.get("r_version")},
        )

ANOSIM_SCRIPT = r"""
suppressPackageStartupMessages(library(vegan))
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
permutations <- as.integer(args[2])
seed <- as.integer(args[3])
d <- as.dist(as.matrix(read.delim(file.path(dir, "distance.tsv"), row.names = 1,
                                  check.names = FALSE)))
groups <- read.delim(file.path(dir, "groups.tsv"), row.names = 1, check.names = FALSE)[[1]]
set.seed(seed)
fit <- anosim(d, grouping = groups, permutations = permutations)
out <- file.path(dir, "result.tsv")
cat("statistic\t", format(fit$statistic, digits = 10), "\n", sep = "", file = out)
cat("p\t", format(fit$signif, digits = 10), "\n", sep = "", append = TRUE, file = out)
cat("permutations\t", permutations, "\n", sep = "", append = TRUE, file = out)
cat("vegan_version\t", as.character(packageVersion("vegan")), "\n", sep = "",
    append = TRUE, file = out)
cat("r_version\t", R.version.string, "\n", sep = "", append = TRUE, file = out)
"""

MANTEL_SCRIPT = r"""
suppressPackageStartupMessages(library(vegan))
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
permutations <- as.integer(args[2])
seed <- as.integer(args[3])
method <- args[4]
d1 <- as.dist(as.matrix(read.delim(file.path(dir, "distance.tsv"), row.names = 1,
                                   check.names = FALSE)))
d2 <- as.dist(as.matrix(read.delim(file.path(dir, "distance2.tsv"), row.names = 1,
                                   check.names = FALSE)))
set.seed(seed)
fit <- mantel(d1, d2, method = method, permutations = permutations)
out <- file.path(dir, "result.tsv")
cat("statistic\t", format(fit$statistic, digits = 10), "\n", sep = "", file = out)
cat("p\t", format(fit$signif, digits = 10), "\n", sep = "", append = TRUE, file = out)
cat("method\t", method, "\n", sep = "", append = TRUE, file = out)
cat("vegan_version\t", as.character(packageVersion("vegan")), "\n", sep = "",
    append = TRUE, file = out)
cat("r_version\t", R.version.string, "\n", sep = "", append = TRUE, file = out)
"""


def _write_matrix(path: Path, values, names) -> None:
    """Write a square matrix with a header, the format the R scripts read."""
    with path.open("w", encoding="utf-8") as handle:
        handle.write("sample\t" + "\t".join(names) + "\n")
        for name, row in zip(names, values):
            handle.write(name + "\t" + "\t".join(f"{float(v):.10g}" for v in row) + "\n")


def anosim(distances, names, labels, *, permutations: int = DEFAULT_PERMUTATIONS,
           seed: int = 1) -> AnalysisResult:
    """ANOSIM through vegan::anosim.

    Kept because reviewers ask for it, not because it is better than PERMANOVA: ANOSIM
    compares ranked distances between and within groups and is sensitive to unequal
    dispersion, which is exactly what PERMDISP is for. Both are reported so the difference
    is visible.
    """
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        _write_inputs(directory, distances, names, None)
        with (directory / "groups.tsv").open("w", encoding="utf-8") as handle:
            handle.write("sample\tgroup\n")
            for name, label in zip(names, labels):
                handle.write(f"{name}\t{label}\n")
        code, _, error = _run(ANOSIM_SCRIPT, [str(directory), str(permutations), str(seed)],
                              directory)
        if code != 0:
            return AnalysisResult("anosim", "not_run", f"R failed: {error.strip()[:300]}",
                                  params={"seed": seed, "permutations": permutations})
        values = _read_key_values(directory / "result.tsv")
        return AnalysisResult(
            "anosim",
            "ok",
            values={"r": values.get("statistic"), "p": values.get("p")},
            params={"seed": seed, "permutations": permutations, "engine": "vegan::anosim",
                    "vegan": values.get("vegan_version"), "r": values.get("r_version")},
        )


def mantel(distance_a, distance_b, names, *, method: str = "spearman",
           permutations: int = DEFAULT_PERMUTATIONS, seed: int = 1) -> AnalysisResult:
    """Mantel test between two distance matrices, through vegan::mantel."""
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        _write_matrix(directory / "distance.tsv", distance_a, names)
        _write_matrix(directory / "distance2.tsv", distance_b, names)
        code, _, error = _run(MANTEL_SCRIPT, [str(directory), str(permutations), str(seed),
                                              method], directory)
        if code != 0:
            return AnalysisResult("mantel", "not_run", f"R failed: {error.strip()[:300]}",
                                  params={"seed": seed, "permutations": permutations})
        values = _read_key_values(directory / "result.tsv")
        return AnalysisResult(
            "mantel",
            "ok",
            values={"r": values.get("statistic"), "p": values.get("p"),
                    "method": values.get("method")},
            params={"seed": seed, "permutations": permutations, "correlation": method,
                    "engine": "vegan::mantel", "vegan": values.get("vegan_version"),
                    "r": values.get("r_version")},
        )

PARTIAL_MANTEL_SCRIPT = r"""
suppressPackageStartupMessages(library(vegan))
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
permutations <- as.integer(args[2])
seed <- as.integer(args[3])
method <- args[4]
read_matrix <- function(name) as.dist(as.matrix(read.delim(file.path(dir, name),
                                                          row.names = 1, check.names = FALSE)))
set.seed(seed)
fit <- mantel.partial(read_matrix("distance.tsv"), read_matrix("distance2.tsv"),
                      read_matrix("distance3.tsv"), method = method,
                      permutations = permutations)
out <- file.path(dir, "result.tsv")
cat("statistic\t", format(fit$statistic, digits = 10), "\n", sep = "", file = out)
cat("p\t", format(fit$signif, digits = 10), "\n", sep = "", append = TRUE, file = out)
cat("vegan_version\t", as.character(packageVersion("vegan")), "\n", sep = "",
    append = TRUE, file = out)
cat("r_version\t", R.version.string, "\n", sep = "", append = TRUE, file = out)
"""

INDVAL_SCRIPT = r"""
suppressPackageStartupMessages(library(indicspecies))
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
permutations <- as.integer(args[2])
seed <- as.integer(args[3])
community <- read.delim(file.path(dir, "community.tsv"), row.names = 1, check.names = FALSE)
groups <- read.delim(file.path(dir, "groups.tsv"), row.names = 1, check.names = FALSE)[[1]]
set.seed(seed)
fit <- multipatt(community, groups, func = "IndVal.g", control = how(nperm = permutations))
out <- file.path(dir, "result.tsv")
# fit$sign already carries one row per feature, the statistic per group combination and the
# permutation p-value. Writing it whole is more reliable than re-deriving A*B by index.
sign <- fit$sign
write.table(data.frame(feature = rownames(sign), sign, check.names = FALSE),
            file.path(dir, "indicators.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("vegan_version\t", as.character(packageVersion("indicspecies")), "\n", sep = "",
    file = out)
cat("r_version\t", R.version.string, "\n", sep = "", append = TRUE, file = out)
"""

PHYLO_SIGNAL_SCRIPT = r"""
suppressPackageStartupMessages(library(phytools))
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
tree <- read.tree(file.path(dir, "tree.nwk"))
traits <- read.delim(file.path(dir, "traits.tsv"), row.names = 1, check.names = FALSE)[[1]]
names(traits) <- rownames(read.delim(file.path(dir, "traits.tsv"), row.names = 1,
                                     check.names = FALSE))
out <- file.path(dir, "result.tsv")
k <- phylosig(tree, traits, method = "K", test = TRUE, nsim = 999)
l <- phylosig(tree, traits, method = "lambda", test = TRUE, nsim = 999)
cat("blomberg_k\t", format(k$K, digits = 10), "\n", sep = "", file = out)
cat("blomberg_k_p\t", format(k$P, digits = 10), "\n", sep = "", append = TRUE, file = out)
cat("pagel_lambda\t", format(l$lambda, digits = 10), "\n", sep = "", append = TRUE, file = out)
cat("pagel_lambda_p\t", format(l$P, digits = 10), "\n", sep = "", append = TRUE, file = out)
cat("phytools_version\t", as.character(packageVersion("phytools")), "\n", sep = "",
    append = TRUE, file = out)
cat("r_version\t", R.version.string, "\n", sep = "", append = TRUE, file = out)
"""


def partial_mantel(distance_a, distance_b, distance_c, names, *, method: str = "spearman",
                   permutations: int = DEFAULT_PERMUTATIONS, seed: int = 1) -> AnalysisResult:
    """Mantel of A against B, controlling for C.

    Without the third matrix a Mantel result between community and environment can be a
    spatial artifact: both are autocorrelated, and the correlation is geography wearing two
    hats. Partial Mantel is the cheapest honest control.
    """
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        _write_matrix(directory / "distance.tsv", distance_a, names)
        _write_matrix(directory / "distance2.tsv", distance_b, names)
        _write_matrix(directory / "distance3.tsv", distance_c, names)
        code, _, error = _run(PARTIAL_MANTEL_SCRIPT,
                              [str(directory), str(permutations), str(seed), method], directory)
        if code != 0:
            return AnalysisResult("partial_mantel", "not_run",
                                  f"R failed: {error.strip()[:300]}",
                                  params={"seed": seed, "permutations": permutations})
        values = _read_key_values(directory / "result.tsv")
        return AnalysisResult(
            "partial_mantel",
            "ok",
            values={"r": values.get("statistic"), "p": values.get("p")},
            params={"seed": seed, "permutations": permutations, "correlation": method,
                    "engine": "vegan::mantel.partial",
                    "vegan": values.get("vegan_version"), "r": values.get("r_version")},
        )


def indval(counts, names, labels, *, permutations: int = DEFAULT_PERMUTATIONS,
           seed: int = 1) -> AnalysisResult:
    """Indicator species analysis (IndVal.g) through indicspecies::multipatt.

    IndVal combines a feature's specificity to a group with its fidelity within it, so a
    feature that is exclusive but rare scores low, and so does one that is common but
    everywhere. That combination is why it is preferred over a plain differential test when
    the question is "which taxa define this group".
    """
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        features = sorted({f for row in counts.values() for f in row})
        with (directory / "community.tsv").open("w", encoding="utf-8") as handle:
            handle.write("sample\t" + "\t".join(features) + "\n")
            for name in names:
                row = [str(int(counts[name].get(f, 0))) for f in features]
                handle.write(name + "\t" + "\t".join(row) + "\n")
        with (directory / "groups.tsv").open("w", encoding="utf-8") as handle:
            handle.write("sample\tgroup\n")
            for name, label in zip(names, labels):
                handle.write(f"{name}\t{label}\n")
        code, _, error = _run(INDVAL_SCRIPT, [str(directory), str(permutations), str(seed)],
                              directory)
        if code != 0:
            return AnalysisResult("indval", "not_run", f"R failed: {error.strip()[:300]}",
                                  params={"seed": seed, "permutations": permutations})
        values = _read_key_values(directory / "result.tsv")
        indicators = []
        path = directory / "indicators.tsv"
        if path.is_file():
            lines = path.read_text(encoding="utf-8").splitlines()
            header = lines[0].split("\t")
            for line in lines[1:]:
                parts = line.split("\t")
                if len(parts) != len(header):
                    continue
                row = dict(zip(header, parts))
                # multipatt returns one row per feature with a statistic per group
                # combination. The best combination is the one to report, and a feature with
                # a weak statistic is not an indicator whatever its p-value says.
                statistics = [float(v) for k, v in row.items()
                              if k.startswith("s.") and v not in ("", "NA")]
                best = max(statistics) if statistics else 0.0
                if best < INDVAL_MIN_STATISTIC:
                    continue
                indicators.append({
                    "feature": row.get("feature"),
                    "indval": round(best, 4),
                    "p": row.get("p.value"),
                })
            indicators.sort(key=lambda item: -item["indval"])
        return AnalysisResult(
            "indval",
            "ok",
            values={"indicators": indicators[:100], "count": len(indicators)},
            params={"seed": seed, "permutations": permutations, "statistic": "IndVal.g",
                    "engine": "indicspecies::multipatt",
                    "indicspecies": values.get("vegan_version"),
                    "r": values.get("r_version")},
        )


def phylogenetic_signal(newick: str, traits: dict[str, float]) -> AnalysisResult:
    """Blomberg's K and Pagel's lambda through phytools::phylosig."""
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        (directory / "tree.nwk").write_text(newick, encoding="utf-8")
        with (directory / "traits.tsv").open("w", encoding="utf-8") as handle:
            handle.write("taxon\tvalue\n")
            for taxon, value in traits.items():
                handle.write(f"{taxon}\t{value}\n")
        code, _, error = _run(PHYLO_SIGNAL_SCRIPT, [str(directory)], directory)
        if code != 0:
            return AnalysisResult("phylogenetic_signal", "not_run",
                                  f"R failed: {error.strip()[:300]}")
        values = _read_key_values(directory / "result.tsv")
        return AnalysisResult(
            "phylogenetic_signal",
            "ok",
            values={"blomberg_k": values.get("blomberg_k"),
                    "blomberg_k_p": values.get("blomberg_k_p"),
                    "pagel_lambda": values.get("pagel_lambda"),
                    "pagel_lambda_p": values.get("pagel_lambda_p")},
            params={"engine": "phytools::phylosig",
                    "phytools": values.get("phytools_version"),
                    "r": values.get("r_version")},
        )
