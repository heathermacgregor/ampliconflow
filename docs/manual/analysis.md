# Analysis

A release can describe itself. `ampflow analyse` reads the release and writes the statistics, the report and the figures. It does not need the run directory.

```bash
ampflow analyse <release> --all
```

The command writes these files into the release:

| Path | Content |
| --- | --- |
| `analysis/analysis_report.md` | the report, in Markdown |
| `analysis/analysis_report.json` | the same results, for a program |
| `analysis/summary.json` | which analyses ran, were skipped or failed, and the reason |
| `analysis/figures/*.svg` | one panel for each figure that the release supports |
| `analysis/provenance.jsonl` | one entry for each step, linked by `step_id` and `parent` |

The post-release QC runs first, and its section is at the top of the report.

## Choose the analyses

```bash
ampflow analyse <release> --list
```

The command prints the analyses that apply and the analyses that do not, with the reason for each skip. Use `--analysis <name>` to run one analysis. Use `--no-figures` to write the report without the panels.

A release that cannot support an analysis still gets the report. The analysis appears as `skipped` or `failed` with the reason. A release that was not built because one statistic was unavailable is worse than a release with a clear gap.

## Read the report

The report gives the result and the caveat together. Read three numbers before you write about a difference between groups:

- **R²**: how much of the distance the factor explains. A significant F with a small R² is a real factor with a weak effect.
- **p**: the permutation p-value. The smallest value at 999 permutations is 0.001. A p-value of 0 cannot be produced, and a report that shows one is wrong.
- **PERMDISP**: whether the groups differ in spread. A significant PERMANOVA alone cannot separate a shifted centroid from an unequal dispersion.

The report marks the columns with a `qc_` or `run_` prefix as diagnostics. If one of these columns explains more than a study factor, the report names it as a batch signature and not as biology.

## Read the figures

The figures are plain SVG. They need no plotting library, and they stay readable in a browser, in a paper draft or in a slide.

The PCoA panel is square, with the same scale on both axes. A panel that stretches one axis shows structure that the data do not have. Each beta metric has its own panel, because the metrics answer different questions.

A panel that the command cannot draw is named in `skipped`. It does not disappear without a message.

## Limits

These conditions stop an analysis, and the report gives the reason:

- fewer than 12 samples;
- fewer than two levels in the factor;
- a level with fewer than three members.

A permutation test on five samples gives a random number with a p-value attached. To report it invites a claim that the data cannot support.

```{dropdown} Design decision: the statistics that run here, and the statistics that run in R
The list of useful methods is longer than the list of methods worth writing again. This page records the divide and the reason.

The rule has three parts. A method is implemented in the package when it is short and exactly specifiable. A method is implemented in the package when a case with a known answer can test it. A method is sent to R when it has a curated reference implementation, when the fit has many internal choices, or when the citation expects the original software.

#### Normalisation and compositional transforms

| Method | Where | Notes |
| --- | --- | --- |
| TSS | here | closure to proportions; same operation as `relative` |
| CLR | here | multiplicative zero replacement; rows sum to zero |
| ALR | here | one reference feature; n-1 coordinates |
| ILR | here | Helmert basis; keeps Aitchison distance exactly |
| RLE | here | size factors; scales with depth |
| TMM | here | size factors; normalises composition, so an exact doubling returns 1, not 2 |
| CSS | here | cumulative sum at a quantile; adapts to composition |

RLE, TMM and CSS disagree by design. A pipeline that offers all three and reports which one gave each number is honest. A pipeline that adds 1 to every cell and calls it normalisation is not.

#### Alpha diversity

| Category | Metrics | Status |
| --- | --- | --- |
| Richness | observed, Chao1 | here |
| Evenness | Pielou | here |
| Diversity | Shannon, Simpson, inverse Simpson | here |
| Dominance | Berger-Parker | here |
| Other | Fisher's alpha, Good's coverage | here |
| Phylogenetic | Faith's PD, phylogenetic entropy, PQE | needs the tree; second pass |

For a group comparison, the package uses Welch's t-test and the Wilcoxon rank-sum test with two levels. It uses one-way ANOVA and Kruskal-Wallis with more levels. It reports effect sizes (Cohen's d, eta squared) and Benjamini-Hochberg adjustment across metrics with the p-values.

ACE is absent. It is a richness estimator with a long record of instability. Chao1 covers the same ground with a clearer assumption.

#### Beta diversity

| Distance | Where |
| --- | --- |
| Bray-Curtis | here, on proportions |
| Jaccard | here, presence and absence |
| Aitchison | here, Euclidean on CLR |
| UniFrac, weighted and unweighted | R (`phyloseq`); needs the tree |
| Manhattan, Euclidean, Canberra, Kulczynski, Gower, AltGower, Morisita, Horn, Mountford | R (`vegan::vegdist`) |
| Raup, binomial, Chao | R (`vegan`); these are presence and absence distances or abundance-model distances, and they behave very differently |
| Cao | R (`vegan`); sensitive to rare taxa |
| Mahalanobis | R; meaningful only when the features are fewer than the samples |

To write a second `vegdist` would gain nothing. It would also invite a silent disagreement with every published table.

#### Ordination

| Method | Where |
| --- | --- |
| PCoA | here |
| PCA | here, on CLR or Hellinger coordinates |
| NMDS | R (`vegan::metaMDS`); a hand-written SMACOF failed its own test and was removed |
| CA, DCA, CCA, RDA, db-RDA | R (`vegan`) |
| DPCoA | R (`ade4`); needs the tree |
| DEICODE | a separate Python package; optional, not part of the default run |

#### Community tests

| Test | Where |
| --- | --- |
| PERMANOVA | here |
| PERMDISP | here |
| ANOSIM | R (`vegan::anosim`); reported beside PERMANOVA, so a disagreement is visible |
| Mantel | R (`vegan::mantel`) |
| Partial Mantel | R; not yet |
| Multi-factor PERMANOVA with marginal terms and strata | R (`adonis2`) |

:::{admonition} What the differential abundance test does
:class: greybox
The test compares the CLR values of each feature between the levels of one factor. It uses the Wilcoxon rank-sum test for two levels and Kruskal-Wallis for more. It applies Benjamini-Hochberg correction across every feature that it tests, an effect-size gate on Cliff's delta, and a prevalence filter. The record gives the number of tests and the correction, because the family size is the part most often left out.
:::

:::{admonition} Caveat: compositional propagation
:class: caveat
When one feature changes strongly, every CLR coordinate moves and unrelated features appear to differ. In the self-test, 5 of 41 features passed q < 0.05 with |delta| between 0.3 and 0.4, when only one feature was planted. The module now flags this case by the percent of features that change. For a publishable claim, use a compositional model (ANCOM-BC2, LinDA, MaAsLin2) and not CLR with a rank test.
:::

#### Differential abundance

| Method | Where | Caveat |
| --- | --- | --- |
| ANCOM-BC2, LinDA, fastANCOM, ZicoSeq, corncob, LDM, DESeq2, edgeR, limma-voom, metagenomeSeq, ALDEx2, MaAsLin2 | R and Bioconductor | none is correct across pooled studies without study as a covariate or a random effect |

These methods are called through a runner. They are not written again here. The runner records the package version, the formula, the reference level and the multiple-testing family. A differential abundance result without its design formula cannot be reproduced.

#### Networks

SparCC, SPIEC-EASI, CCLasso, SPRING, COZINE, HARMONIES, FlashWeave, SECOM, gCoda, the centrality and modularity measures, and NetCoMi for differential networks all have R or Julia implementations.

The blocker is not code. It is sample size. A correlation network from 20 samples is a picture of noise. The gate must be a minimum sample count for each group and a stated sparsity assumption.

#### Assembly, dynamics and phylogeny

| Method | Where | Note |
| --- | --- | --- |
| iCAMP | R | needs a tree and a species pool; the null model is the method |
| OU state-space models | R | needs a time series, which most studies do not have |
| gLV models | R and Python | identifiability needs many time points |
| Blomberg's K, Pagel's lambda | R (`phytools`) | needs the tree |
| IndVal | R (`indicspecies`) | can be implemented here later; the permutation scheme is the subtle part |
| Levins' niche breadth | here | short and exact; belongs with alpha |

#### Source tracking

SourceTracker, FEAST and SourceID-NMF have R implementations or dedicated implementations. All of them need a declared set of source environments. That set is a question of study design, not a pipeline default.

#### Oligotyping and sub-ASV analysis

This work needs a separate tool and a decision about entropy thresholds. It is not a default stage.

:::{admonition} What PID does
:class: greybox
PID divides the information that two taxa carry about an outcome into three parts: redundancy (shared), unique parts, and synergy (visible only together). The two-predictor case is exact, so no estimator choice is involved. The entropies are plug-in with the Miller-Madow correction. The permutation null shuffles the outcome and keeps the dependence between the two predictors.
:::

:::{admonition} Caveat
:class: caveat
Three or more predictors need I_min or BROJA, and the answer depends on which one you use. A negative component means that the plug-in estimates are inconsistent for that table. The module then sets a caveat string, and it does not clip the value. Measured on RMQS with nuclear contamination status as the outcome, the largest genus MI was 0.001 bits with p = 0.31, and redundancy came out at -1e-5. That is a null result, not a decomposition.
:::

#### The R bridge

R-backed methods are called through `rbridge.py`. The package does not write them again. The contract is plain:

- Python writes a square distance matrix and a sample-by-factor table as TSV into a temporary directory.
- R reads the files, runs the method, and writes key and value results plus a matrix.
- Python reads the result and records the R version and the package version in the analysis record.

The format is TSV, not JSON, because `jsonlite` is one more package that can be absent. A missing package must not be the reason that an analysis cannot run.

Every result carries the `vegan` and `r` versions, the seed and the permutation count. A number can then be reproduced, or shown to be irreproducible.

The bridge prefers a dedicated `rstats` conda environment and falls back to the `dada2` environment. Current state on LRC: `rstats` with vegan 2.7.5, verified by a run of `metaMDS` and `dbrda` on data with two separated blocks. NMDS stress 0.0 and db-RDA R² 0.9998, with the group term at p 0.01 and a residual row. That is what a working call looks like.

#### What this means in practice

Every release carries the methods that are implemented here, because they are cheap and deterministic.

The R-backed methods run when the release has the inputs that they need. In practice that means a tree for anything phylogenetic, and covariates for anything constrained.

Each result records its tool, version, parameters, seed and reference. A reader can then tell a method that ran from a method that was skipped.
```

```{dropdown} Design decision: how alpha, beta, PCoA, PERMANOVA and PERMDISP are computed
#### Decision

The pipeline runs the ordination and the community tests. It runs them on every release. The web builder does not run them.

A release must answer this question: do these groups differ? A release that cannot answer it is incomplete.

The release contains PCoA, PERMANOVA and PERMDISP. The code is pure Python on numpy. The transform chain from `transforms.py` is in the provenance record.

The release does not contain NMDS or SEM. This is a decision, and the reason is below.

#### Alpha diversity

The pipeline calculates these values for each sample:

- observed features;
- Shannon index, natural log;
- Gini-Simpson index;
- Pielou evenness;
- Chao1 index with bias correction.

Two decisions matter more than the formulas.

**Depth is reported, not assumed.** Shannon and richness rise with sequencing depth. A table of alpha values without the read counts invites a comparison between a deep sample and a shallow sample. Each value carries `reads_used` and the `depth` of the sample.

**Rarefaction is an option, not a default.** `rarefy="min"` subsamples each sample to the smallest depth, with a cap of 20,000 reads. This makes the samples comparable and discards reads.

If you do not rarefy, you keep all reads and the comparison includes depth effects. The pipeline reports both values: the rarefied metrics and the depth. The reader sees the cost. The subsample is without replacement from the read pool, with a fixed seed.

**Chao1 counts features, not reads.** A feature seen ten times is one feature. Thus S_obs is 1 and the correction is 0. Ten features, each seen once, give 1 + 10·9/2 = 55. This difference looks minor. It is the most common error with this estimator.

The pipeline verifies these values against cases that you can calculate by hand:

- two equally common features give Shannon ln 2 = 0.693147, Simpson 0.5 and Pielou 1.0;
- one feature gives Shannon 0 and Chao1 1.

The release does not yet contain Faith's phylogenetic diversity. It needs the tree. The pipeline builds the tree after the table. PD thus belongs to a second pass over the release, not to the first analysis run.

:::{admonition} What these methods do
:class: greybox
Alpha diversity summarises one sample. Beta diversity compares samples through a distance matrix. PERMANOVA divides that matrix to test group differences. PERMDISP tests if the groups differ in spread rather than in position. The pipeline tests each factor twice, on Bray-Curtis and on Aitchison distance. The two distances answer different questions.
:::

:::{admonition} Caveat
:class: caveat
A permutation p-value on fewer than 12 samples is a random number. Below the gate, the result is "not run" with the reason. It is not a number. A significant PERMANOVA without PERMDISP cannot separate shifted centroids from unequal dispersion.
:::

#### PCoA

The method is Gower double centring of the squared distance matrix, then an eigen-decomposition.

The eigenvalues give the explained variance of each axis. The pipeline counts and reports the negative eigenvalues. They measure the distance from Euclidean. A Bray-Curtis distance on a compositional table is not Euclidean.

A PCoA that hides its negative eigenvalues misleads the reader about the structure in the first two axes.

#### PERMANOVA

The pseudo-F compares the between-group and within-group sums of squared distances.

The null is exchangeability of labels. The test permutes the labels and counts how often the permuted F reaches the observed value. The p-value is `(exceed + 1) / (permutations + 1)`. This value is never zero.

With 999 permutations, the smallest p-value is 0.001. A p-value of 0 would claim more than the test can know.

The report gives R² with F. A significant F with a small R² means the factor is real and explains little. This is a different finding from a strong effect. Do not put both under "significant".

#### PERMDISP with every PERMANOVA

A significant PERMANOVA can mean shifted centroids. It can also mean unequal spread. PERMDISP tests the second case.

The method is distance from each sample to its group centroid in PCoA space, then a permutation F on those distances.

The report gives both numbers together. The reader then sees when location and dispersion cannot be separated. To report one without the other is the most common error in this analysis.

#### Aitchison as a second distance

The pipeline tests each factor twice: Bray-Curtis on counts and Euclidean on CLR coordinates.

The two distances answer different questions. A disagreement between them gives information. It is not a defect.

CLR needs the zero handling that `transforms.py` describes.

#### Gates

The pipeline returns `not_run` with the reason in three cases:

- fewer than 12 samples;
- fewer than 2 levels;
- a level with fewer than 3 members.

A permutation test on five samples gives a random number with a p-value. To report it invites a claim that the data cannot support.

#### NMDS and SEM are not here

A hand-written SMACOF implementation gave stress values near 4e5 on data with two clear clusters. That shows a broken optimiser, not a difficult dataset.

To ship it would put a number in every release that no reviewer can trust.

NMDS will use `vegan::metaMDS` in R. There, the stress value has a meaning and the code has tests. SEM will also use R, because a path model needs a proper specification.

The lesson is simple. A statistical routine is not complete when it runs. It is complete when a case with a known answer gives that answer.

#### In the release

`ampflow publish` runs the analyses and writes `analysis/` into the release. The directory contains one JSON file for each analysis, `summary.json` and `provenance.jsonl`. The entries in `provenance.jsonl` are linked by `step_id` and `parent`. The manifest carries the summary and the hash of the chain.

The pipeline selects the factors from the metadata. A factor must have a value for each sample, at most 20 levels and at most 6 factors. This limit prevents a study with 40 covariates from starting 120 permutation tests.

The analysis is an annex. If numpy or R is missing, or the table is too small, the pipeline still writes the release. `analysis/summary.json` then says `skipped` or `failed` with the reason.

A release that was not built because one statistic was unavailable is worse than a release with a clear gap.

Measured on PRJEB30319:

- 53 samples and 5 factors;
- 36 analyses;
- PCoA with 10 axes, the first at 10.1 percent;
- PERMANOVA p 0.01 for host subject and 0.865 for oxygenation;
- nine alpha metrics compared for each factor;
- a chain of 36 steps whose parent links all verify.

#### What is verified

- PCoA on three collinear points explains 100 percent on the first axis and puts the ends in symmetric positions.
- PERMANOVA on two separated blocks gives pseudo-F 1169, R² 0.99 and p 0.005 at 199 permutations.
- PERMANOVA on shuffled labels gives p 0.415.
- PERMDISP separates equal dispersion (F 2.26, p 0.155) from unequal dispersion (F 33.9, p 0.005) at 20 samples per group.
- The gates return `not_run` with a reason for 5 samples.
```

```{dropdown} Design decision: random matrix theory, networks and spatial statistics
The project added three families of method to find structure. They share one failure mode. Each gives a number that looks like a result when the data cannot support a result.

This page gives four things for each family:

- what it calculates;
- what it refuses to calculate;
- the checks that found an error;
- the caveat that travels with the number.

#### Random matrix theory

`ampliconflow.rmt` tests if a correlation matrix has more structure than noise.

:::{admonition} What this does
:class: greybox
The module transforms the counts with CLR, centres and standardises each feature, and compares the correlation spectrum with the Marchenko-Pastur bulk. A largest eigenvalue outside the bulk is evidence of structure that the null cannot reproduce. The module reports two statistics: the count of eigenvalues above the bulk and the largest eigenvalue with its permutation p-value.
:::

- The order of operations is CLR, then column centring, then correlation. Column centring is necessary. CLR removes the row mean only. Without column centring, the diagonal is not 1 and the trace is larger than p.
- A missing column centring produced a "correlation" eigenvalue of 288.9 for a matrix with 133 features. That value is impossible. After the fix, the p-value of one study changed from 1.0 to 0.005.
- The module uses two nulls. Marchenko-Pastur gives the asymptotic bulk:

  $$
  \lambda_{\pm} = \left(1 \pm \sqrt{p/n}\right)^2 \sigma^2
  $$

  The second null is a count-permutation null. It calculates CLR again for each permutation.
- Quote the permutation null. Amplicon counts are sparse and over-dispersed. Do not permute CLR columns instead of counts. That method is wrong and was measured to be wrong: it gave a null top eigenvalue of 535 against a bulk edge of 2.39.
- The p-value is for the largest eigenvalue. The module reports the count above the bulk as a separate value.
- With $n$ samples and $p$ features, $\operatorname{tr} C = p$. Thus $\lambda_{\max} \le p$ always. A larger value shows that the matrix was not standardised. The count above the bulk stops at 1 when the data have one dominant axis.
- The module has gates: at least 200 samples and 500 features, configurable. The asymptotics need both dimensions. The module caps the features at 2,000 by variance and records the cap.

:::{admonition} Caveat
:class: caveat
Quote the permutation null. Do not permute CLR columns instead of raw counts. On a genus table, that method gave a null top eigenvalue of 535 against a bulk edge of 2.39. It changed a null result into a false signal. Below 200 samples or 500 features, the asymptotics do not apply. The test then returns "not run", not a p-value.
:::

Runtime: 199 permutations with p = 2,000 takes about 40 s. The module uses power iteration on the top eigenvalue, not one eigendecomposition for each permutation.

#### Co-occurrence networks and modularity

`ampliconflow.network_rmt` builds a graph. It also describes the structure of the graph.

:::{admonition} What this does
:class: greybox
The module tests each feature pair with Fisher's z and corrects across pairs with Benjamini-Hochberg. It applies an effect-size floor, so significance at large n does not fill the graph with small correlations. It then partitions the connected graph with Leiden, measures modularity, and reports component sizes, module sizes and the taxa with the highest betweenness.
:::

- The edge test uses Fisher's $z = \operatorname{arctanh}(r)$ for each pair, with standard error $1/\sqrt{n-3}$. It corrects with Benjamini-Hochberg across pairs and applies an explicit effect-size floor.
- The report gives the floor and the 95th percentile of |r| from a count-permutation null. The reader can separate statistical significance from practical significance.
- No correlation cutoff can move the thresholded matrix inside the bulk when the dominant axis is real. Measured on a table with 133 genera: at |r| ≥ 0.99 the largest eigenvalue was still 11.0, against a bulk edge of 2.51.
- The cutoff is an effect size, and the report says so.
- `structure()` returns the components, the module sizes, the modularity and a verdict. It also returns `communities_interpretable` and a `caveat` string.
- Below Q = 0.3 the caveat says that the partition is not evidence of modular structure. The figure prints this caveat as a banner. A consumer cannot take the community count without the caveat.
- Leiden is the default partition, with `igraph` and `leidenalg`. Louvain is the fallback. If both methods agree, the partition is a property of the graph.
- The layout is LinLog with overlap removal. Fruchterman-Reingold merged dense cores. The drawing omits isolated nodes, and the caption states this.

:::{admonition} Caveat
:class: caveat
Modularity below 0.3 is reported as "not modular". The record carries `communities_interpretable: false` and a caveat string. The figure prints the caveat as a banner. No correlation cutoff can move the thresholded matrix inside the bulk when the dominant axis is real: at |r| >= 0.99 the largest eigenvalue was still 11.0, against a bulk edge of 2.51.
:::

Measured example: a 16S genus network with 133 nodes and 1,837 edges. 42 nodes are isolated and 91 are connected. Leiden gives 7 communities and Q = 0.04. The correct description is core-periphery, not modular.

#### Spatial statistics

`ampliconflow.spatial` calculates a variogram, fits a model and cross-validates kriging.

:::{admonition} What this does
:class: greybox
The module calculates haversine distances and removes a linear trend in latitude and longitude. It bins the semivariance with pair counts and fits nugget, sill and range by bounded least squares. It then cross-validates ordinary kriging with a local neighbourhood. The report gives the trend, the fitted parameters and the RMSE against the observed standard deviation.
:::

- The distances are haversine kilometres.
- The module removes a linear trend in latitude and longitude before the variogram. It reports the trend. A trend raises the long-lag semivariance and makes the fitted sill too large.
- The fit is bounded least squares on nugget, sill and range.
- A grid search was tried first. It gave a range of 900 km for a planted field with a range of 150 km, because the sill was fixed to a multiple of the largest binned value.
- Cross-validation uses local kriging with the 60 nearest neighbours on a random subset. Both values are in the record.
- Global kriging at 1,679 points costs O(n³) for each prediction. It cannot use leave-one-out.
- A nugget above 75 percent of the sill raises a caveat. The variance is then mostly unstructured at the sampling density. Kriging adds little to the mean.

:::{admonition} Caveat
:class: caveat
A nugget above 75 percent of the sill means that the variance is mostly unstructured at the sampling density. Kriging then adds little to the mean. Report the cross-validation ratio, not the map. A kriged surface always looks plausible.
:::

The model is exponential or spherical:

$$
\gamma(h) = c_0 + (c - c_0)\left(1 - e^{-h/a}\right)
$$

Here $c_0$ is the nugget, $c$ is the sill and $a$ is the range.

Measured on RMQS Shannon diversity: 1,679 samples on a 16 km grid.

- spherical model;
- range 109 km;
- nugget / sill 0.94;
- cross-validation RMSE 0.275, against an observed SD of 0.303.

The conclusion: diversity has almost no structure at the grid spacing. A kriged map of it would be a map of noise with a slight smooth.

#### What is deliberately absent

**A scatter of complex eigenvalues with the circular law.** The circular law describes non-symmetric random matrices. A correlation matrix is symmetric. Its eigenvalues are real. A circle around them is decoration.

**May stability.** This needs a directed interaction matrix. Co-occurrence data do not identify one.

The earlier version of that figure also had a rightmost eigenvalue of 280. That value compressed the other 132 eigenvalues onto the axis. The figure was unreadable and also inapplicable.

**INLA and SPDE.** These are a planned extension. The model is written and the packages are installed. The bundled binary needs a newer glibc than the compute nodes have. A source build is the remaining step. Until that build runs, the variogram is the spatial answer of record.
```
