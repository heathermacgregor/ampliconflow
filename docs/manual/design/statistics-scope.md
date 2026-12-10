# Statistical scope: what runs here, what runs through R

The list of methods worth having is much longer than the list worth reimplementing. This page
records the split and the reason, so nobody adds a fourth version of Bray-Curtis by accident.

The rule: a method is implemented here when it is short, exactly specifiable, and testable
against a case whose answer can be worked out by hand. A method is called out to R when it
carries a curated reference implementation, a model-fitting procedure with many internal
choices, or a citation that expects the original software.

## Normalisation and compositional transforms

| Method | Where | Notes |
| --- | --- | --- |
| TSS | here | closure to proportions; same operation as `relative` |
| CLR | here | multiplicative zero replacement, rows sum to zero |
| ALR | here | one reference feature; n-1 coordinates |
| ILR | here | Helmert basis; preserves Aitchison distance exactly |
| RLE | here | size factors; scales with depth |
| TMM | here | size factors; normalises composition, so an exact doubling returns 1, not 2 |
| CSS | here | cumulative sum at a quantile; adapts to composition |

RLE, TMM and CSS disagree by design. A pipeline that offers all three and reports which one
produced a number is honest; one that quietly uses `+1` and calls it normalisation is not.

## Alpha diversity

| Category | Metrics | Status |
| --- | --- | --- |
| Richness | observed, Chao1 | here |
| Evenness | Pielou | here |
| Diversity | Shannon, Simpson, inverse Simpson | here |
| Dominance | Berger-Parker | here |
| Other | Fisher's alpha, Good's coverage | here |
| Phylogenetic | Faith's PD, phylogenetic entropy, PQE | needs the tree; second pass |

Group comparison: Welch's t-test and Wilcoxon rank-sum for two levels; one-way ANOVA and
Kruskal-Wallis for more. Effect sizes (Cohen's d, eta squared) and Benjamini-Hochberg
adjustment across metrics are reported with the p-values. ACE is not included: it is a
richness estimator with a long history of instability, and Chao1 covers the same ground with
a clearer assumption.

## Beta diversity

| Distance | Where |
| --- | --- |
| Bray-Curtis | here, on proportions |
| Jaccard | here, presence/absence |
| Aitchison | here, Euclidean on CLR |
| UniFrac, weighted and unweighted | R (`phyloseq`), needs the tree |
| Manhattan, Euclidean, Canberra, Kulczynski, Gower, AltGower, Morisita, Horn, Mountford | R (`vegan::vegdist`) |
| Raup, binomial, Chao | R (`vegan`), with the caveat that these are presence/absence or abundance-model distances and behave very differently |
| Cao | R (`vegan`), sensitive to rare taxa |
| Mahalanobis | R, and only meaningful when features are fewer than samples |

Reimplementing `vegdist` would gain nothing and invite silent disagreement with every
published table.

## Ordination

| Method | Where |
| --- | --- |
| PCoA | here |
| PCA | here, on CLR or Hellinger coordinates |
| NMDS | R (`vegan::metaMDS`); a hand-written SMACOF failed its own test and was removed |
| CA, DCA, CCA, RDA, db-RDA | R (`vegan`) |
| DPCoA | R (`ade4`), needs the tree |
| DEICODE | separate Python package; optional, not part of the default run |

## Community tests

| Test | Where |
| --- | --- |
| PERMANOVA | here |
| PERMDISP | here |
| ANOSIM | R (`vegan::anosim`), implemented; reported beside PERMANOVA so a disagreement is visible |
| Mantel | R (`vegan::mantel`), implemented |
| Partial Mantel | R, not yet |
| Multi-factor PERMANOVA with marginal terms and strata | R (`adonis2`) |

:::{admonition} What the differential abundance test does
:class: greybox
Tests each feature's CLR values between the levels of one factor — Wilcoxon rank-sum for two
levels, Kruskal-Wallis for more — with Benjamini-Hochberg across every feature tested, an
effect-size gate on Cliff's delta, and a prevalence filter. The number of tests and the
correction are reported, because the family size is the part most often left out.
:::

:::{admonition} Caveat: compositional propagation
:class: caveat
With one strongly changing feature, every CLR coordinate shifts and unrelated features appear
to differ. In the self-test, 5 of 41 features passed q < 0.05 with |delta| between 0.3 and 0.4
when only one was planted; the module now flags exactly this by percent of features. For
publishable claims use a compositional-aware model (ANCOM-BC2, LinDA, MaAsLin2) rather than
CLR plus a rank test.
:::

## Differential abundance

| Method | Where | Caveat |
| --- | --- | --- |
| ANCOM-BC2, LinDA, fastANCOM, ZicoSeq, corncob, LDM, DESeq2, edgeR, limma-voom, metagenomeSeq, ALDEx2, MaAsLin2 | R/Bioconductor | none is correct across pooled studies without study as a covariate or random effect |

These are not reimplemented. They are called through a runner that records the package
version, the formula, the reference level and the multiple-testing family. A differential
abundance result without its design formula is not reproducible.

## Networks

SparCC, SPIEC-EASI, CCLasso, SPRING, COZINE, HARMONIES, FlashWeave, SECOM, gCoda, and the
centrality and modularity measures, plus NetCoMi for differential networks: R or Julia
implementations, all of them. The blocker is not code, it is sample size: a correlation
network from 20 samples is a picture of noise. The gate should be a minimum sample count per
group and a stated sparsity assumption.

## Assembly, dynamics and phylogeny

| Method | Where | Note |
| --- | --- | --- |
| iCAMP | R | needs a tree and a species pool; the null model is the method |
| OU state-space models | R | needs a time series, which most studies do not have |
| gLV models | R/Python | identifiability needs many time points |
| Blomberg's K, Pagel's lambda | R (`phytools`) | needs the tree |
| IndVal | R (`indicspecies`) | could be implemented here later; the permutation scheme is the subtle part |
| Levins' niche breadth | here | short and exact; belongs with alpha |

## Source tracking

SourceTracker, FEAST, SourceID-NMF: R or dedicated implementations. All require a declared
source environment set, which is a study-design question, not a pipeline default.

## Oligotyping and sub-ASV analysis

Requires a separate tool and a decision about entropy thresholds. Not a default stage.

:::{admonition} What PID does
:class: greybox
Decomposes the information two taxa carry about an outcome into redundancy (shared), unique
parts, and synergy (only visible together). The two-predictor case is exact, so no estimator
choice is involved; entropies are plug-in with the Miller-Madow correction and the permutation
null shuffles the outcome, keeping the predictor-predictor dependence intact.
:::

:::{admonition} Caveat
:class: caveat
Three or more predictors need I_min or BROJA and the answer depends on which. A negative
component means the plug-in estimates are inconsistent for that table; the module then sets a
caveat string rather than clipping the value. Measured on RMQS with nuclear contamination
status as the outcome, the largest genus MI was 0.001 bits with p = 0.31, and redundancy came
out at -1e-5, which is a null result, not a decomposition.
:::

## The R bridge

R-backed methods are called, not reimplemented, through `rbridge.py`. The contract is
deliberately plain:

- Python writes a square distance matrix and a sample-by-factor table as TSV into a temporary
  directory.
- R reads them, runs the method, and writes key/value results plus a matrix.
- Python parses the result and records the R version and the package version in the analysis
  record.

TSV rather than JSON because `jsonlite` is one more package that can be missing, and a
missing package should not be the reason an analysis cannot run. Every result carries
`vegan` and `r` versions, the seed and the permutation count, so a number can be reproduced
or shown to be irreproducible.

The bridge prefers a dedicated `rstats` conda environment and falls back to the `dada2`
environment. Current state on LRC: `rstats` with vegan 2.7.5, verified by running
`metaMDS` and `dbrda` on data with two separated blocks. NMDS stress 0.0, db-RDA R² 0.9998
with the group term at p 0.01 and a residual row, which is what a working call looks like.

## What this means in practice

Every release carries the methods implemented here, because they are cheap and deterministic.
The R-backed methods run when the release has the inputs they need, which in practice means a
tree for anything phylogenetic, and covariates for anything constrained. Each result records
its tool, version, parameters, seed and reference, so a reader can tell a method that ran
from a method that was skipped.
