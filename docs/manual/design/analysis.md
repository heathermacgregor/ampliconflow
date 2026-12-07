# Downstream statistics

## Decision

Ordination and community tests run inside the pipeline, on every release, not in the web
builder. A release that cannot answer "do these groups differ" is incomplete.

Shipped and verified: PCoA, PERMANOVA and PERMDISP, in pure Python on numpy, with the
transform chain from `transforms.py` recorded in provenance.

Not shipped: NMDS and SEM. Their absence is deliberate, and the reason is below.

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

## What is verified

- PCoA on three collinear points explains 100 percent on the first axis and places the ends
  symmetrically.
- PERMANOVA on two separated blocks: pseudo-F 1169, R² 0.99, p 0.005 at 199 permutations.
- PERMANOVA on shuffled labels: p 0.415.
- PERMDISP distinguishes equal dispersion (F 2.26, p 0.155) from unequal (F 33.9, p 0.005)
  at 20 samples per group.
- The gates return `not_run` with a reason for 5 samples.
