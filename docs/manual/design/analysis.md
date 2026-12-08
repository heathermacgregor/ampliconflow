# Downstream statistics

## Decision

Ordination and community tests run inside the pipeline, on every release, not in the web
builder. A release that cannot answer "do these groups differ" is incomplete.

Shipped and verified: PCoA, PERMANOVA and PERMDISP, in pure Python on numpy, with the
transform chain from `transforms.py` recorded in provenance.

Not shipped: NMDS and SEM. Their absence is deliberate, and the reason is below.

## Alpha diversity

Per sample: observed features, Shannon (natural log), Gini-Simpson, Pielou evenness and
bias-corrected Chao1.

Two decisions matter more than the formulas.

**Depth is reported, not assumed.** Shannon and richness both rise with sequencing depth, so
a table of alpha values without the reads behind them invites a comparison between a deep
sample and a shallow one. Every value carries `reads_used` and the sample's `depth`.

**Rarefaction is offered, not forced.** `rarefy="min"` subsamples every sample to the
smallest depth, capped at 20,000 reads. That makes samples comparable and throws reads away.
Not rarefying keeps every read and makes the comparison depth-confounded. Both are reported:
the rarefied metrics and the depth, so a reader can see what was traded. The subsample is
without replacement from the read pool with a fixed seed, which is the standard rarefaction,
not a bootstrap.

**Chao1 counts features seen once, not reads.** One feature seen ten times is one feature,
so S_obs is 1 and the correction is zero. Ten features each seen once gives
1 + 10·9/2 = 55. The distinction sounds trivial and is the commonest way the estimator is
misapplied.

Verified against values that can be worked out by hand: two equally common features give
Shannon ln 2 = 0.693147, Simpson 0.5 and Pielou 1.0; one feature gives Shannon 0 and
Chao1 1.

Not yet included: Faith's phylogenetic diversity. It needs the tree, and the tree is built
after the table, so PD belongs to a second pass over the release rather than to the first
analysis run.

:::{admonition} What these methods do
:class: greybox
Alpha diversity summarises a sample; beta diversity compares samples through a distance
matrix; PERMANOVA partitions that matrix to test group differences; PERMDISP tests whether
the groups differ in spread rather than position. Every factor is tested twice, on
Bray-Curtis and on Aitchison distance, because the two answer different questions.
:::

:::{admonition} Caveat
:class: caveat
A permutation p-value on fewer than 12 samples is a random number. Below the gate the result
is "not run" with the reason, never a number. A significant PERMANOVA without PERMDISP cannot
distinguish shifted centroids from unequal dispersion.
:::

## PCoA

Gower double centring of the squared distance matrix, then an eigen-decomposition. The
eigenvalues give the explained variance per axis, and negative eigenvalues are counted and
reported because they measure how far the distance is from Euclidean. A Bray-Curtis distance
on a compositional table is not Euclidean, so a PCoA that hides its negative eigenvalues is
misleading about how much of the structure the first two axes actually carry.

## PERMANOVA

The pseudo-F compares the between-group and within-group sums of squared distances. The null
is exchangeability of labels, so the test permutes labels and counts how often the permuted F
reaches the observed one. The p-value is `(exceed + 1) / (permutations + 1)`, which never
returns zero: with 999 permutations the smallest reportable p is 0.001, and claiming 0 would
claim more than the test can know.

R² is reported with F. A significant F on a small R² means the factor is real and explains
little, which is a different finding from a strong effect and should not be collapsed into
"significant".

## PERMDISP, run with every PERMANOVA

A significant PERMANOVA can mean shifted centroids or unequal spread. PERMDISP tests the
second: distance from each sample to its group centroid in PCoA space, then a permutation F
on those distances. Both numbers are written together, so a reader can see when location and
dispersion cannot be separated. Reporting one without the other is the commonest way this
analysis misleads.

## Aitchison as a second distance

Every factor is tested twice: Bray-Curtis on counts, and Euclidean on CLR coordinates. The
two answer different questions, and disagreement between them is informative rather than a
bug. CLR needs the zero handling described in `transforms.py`.

## Gates

Fewer than 12 samples, fewer than 2 levels, or a level with fewer than 3 members is
`not_run` with the reason. A permutation test on five samples is a random number carrying a
p-value, and emitting it invites a claim the data cannot support.

## NMDS and SEM are not here

A hand-written SMACOF implementation produced stress values around 4e5 on data with two
obvious clusters, which is a broken optimiser, not a hard dataset. Shipping it would have put
a number in every release that no reviewer could trust. NMDS will run through R's `vegan`
(`metaMDS`), where stress is interpretable and the implementation is tested; SEM likewise,
where the path model needs a proper specification rather than a hand-rolled fit.

The lesson recorded here is that a statistical routine is not done when it runs. It is done
when a case with a known answer reproduces that answer.

## In the release

`ampflow publish` runs the analyses and writes `analysis/` into the release: one JSON per
analysis, `summary.json`, and `provenance.jsonl` whose entries are chained by `step_id` and
`parent`. The manifest carries the summary and the chain's hash. The factors are chosen from
the metadata automatically: present for every sample, at most 20 levels, at most 6 factors,
which keeps a study with 40 covariates from spawning 120 permutation tests.

The stage is an annex. If numpy or R is missing, or the table is too small, the release is
still written and `analysis/summary.json` says `skipped` or `failed` with the reason. A
release that could not be built because a statistic was unavailable is worse than a release
with a legible gap.

Measured on PRJEB30319: 53 samples, 5 factors detected, 36 analyses written, PCoA with 10
axes (first at 10.1 percent), PERMANOVA p 0.01 for host subject and 0.865 for oxygenation,
nine alpha metrics compared per factor, and a 36-step chain whose parent links verify.

## What is verified

- PCoA on three collinear points explains 100 percent on the first axis and places the ends
  symmetrically.
- PERMANOVA on two separated blocks: pseudo-F 1169, R² 0.99, p 0.005 at 199 permutations.
- PERMANOVA on shuffled labels: p 0.415.
- PERMDISP distinguishes equal dispersion (F 2.26, p 0.155) from unequal (F 33.9, p 0.005)
  at 20 samples per group.
- The gates return `not_run` with a reason for 5 samples.
