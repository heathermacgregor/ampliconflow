# Random matrix, network and spatial methods

Three families of method were added for structure detection. They share a failure mode: each
produces a number that looks like a result when the data cannot support one. This page records
what each computes, what it refuses to compute, and the checks that caught the module being
wrong.

## Random matrix theory

`ampliconflow.rmt` tests whether a correlation matrix has more structure than noise.

:::{admonition} What this does
:class: greybox
Transforms counts with CLR, centres and standardises each feature, and compares the resulting
correlation spectrum against the Marchenko-Pastur bulk. A largest eigenvalue outside the bulk
is evidence of structure that the null cannot reproduce. Two statistics are reported: the
count of eigenvalues above the bulk, and the largest eigenvalue with its permutation p-value.
:::

- CLR transform, **then column centring**, then correlation. Column centring is not optional:
  CLR removes the row mean only, so without it the diagonal is not 1 and the trace exceeds p.
  That bug produced a "correlation" eigenvalue of 288.9 for a 133-feature matrix, which is
  impossible, and it inverted a study's conclusion from p = 1.0 to p = 0.005 once fixed.
- Two nulls. Marchenko-Pastur gives the asymptotic bulk

  $$
  \lambda_{\pm} = \left(1 \pm \sqrt{p/n}\right)^2 \sigma^2
  $$

  and a count-permutation null re-derives CLR for every permutation. The permutation null is the one to quote, because
  amplicon counts are sparse and over-dispersed. Permuting CLR columns instead of counts is
  wrong and was measured to be wrong: it reported a null top eigenvalue of 535 against a bulk
  edge of 2.39.
- The p-value is on the largest eigenvalue, with the count above the bulk reported separately.
  With $n$ samples and $p$ features the correlation matrix has $\operatorname{tr} C = p$, so
  $\lambda_{\max} \le p$ always; a larger value means the matrix was not standardised.
  The count saturates at 1 when one dominant axis exists.
- Gates: at least 200 samples and 500 features (configurable), because the asymptotics need
  both dimensions. Features are capped at 2,000 by variance, and the cap is recorded.

:::{admonition} Caveat
:class: caveat
The permutation null is the one to quote. Permuting CLR columns instead of raw counts is
wrong, and measurably so: it reported a null top eigenvalue of 535 against a bulk edge of
2.39 on a genus table, turning a null result into a false signal. Below 200 samples or 500
features the asymptotics do not apply and the test returns "not run" rather than a p-value.
:::

Runtime: 199 permutations at p = 2,000 takes about 40 s after replacing a per-permutation
eigendecomposition with power iteration on the top eigenvalue.

## Co-occurrence networks and modularity

`ampliconflow.network_rmt` builds a graph and, more importantly, describes its structure.

:::{admonition} What this does
:class: greybox
Tests each feature pair with Fisher's z, corrects across pairs with Benjamini-Hochberg, and
applies an effect-size floor so that significance at large n does not fill the graph with
tiny correlations. Then partitions the connected graph with Leiden, measures modularity, and
reports component sizes, module sizes and the taxa with the highest betweenness.
:::

- Edges: Fisher's $z = \operatorname{arctanh}(r)$ per pair with standard error
  $1/\sqrt{n-3}$, Benjamini-Hochberg across pairs, and an explicit effect-size floor. The floor is reported alongside the 95th percentile of |r| under a count-permutation
  null, so statistical and practical significance are not conflated.
- No correlation cutoff can force the thresholded matrix inside the bulk when the dominant
  axis is real. Measured on a 133-genus table: at |r| ≥ 0.99 the largest eigenvalue was still
  11.0 against a bulk edge of 2.51. The cut is therefore an effect size, and says so.
- `structure()` returns components, module sizes, modularity and a verdict, plus
  `communities_interpretable` and a `caveat` string. Below Q = 0.3 the caveat states that the
  partition is not evidence of modular structure, and the figure prints it as a banner. A
  consumer cannot pick up the community count without the caveat.
- Leiden is the default partition (`igraph` + `leidenalg`), Louvain the fallback. Independent
  agreement between them is evidence the partition is a property of the graph.
- The layout is LinLog with overlap removal; Fruchterman-Reingold collapsed dense cores.
  Isolated nodes are omitted from the drawing and stated in the caption.

:::{admonition} Caveat
:class: caveat
Modularity below 0.3 is reported as "not modular" and carries a machine-readable
`communities_interpretable: false` plus a caveat string, and the figure prints the caveat as a
banner. No correlation cutoff can force the thresholded matrix inside the bulk when the
dominant axis is real: at |r| >= 0.99 the largest eigenvalue was still 11.0 against a bulk
edge of 2.51.
:::

Measured example: a 16S genus network with 133 nodes, 1,837 edges, 42 isolated, 91 connected,
7 Leiden communities and Q = 0.04. The honest description is core-periphery, not modular.

## Spatial statistics

`ampliconflow.spatial` estimates a variogram, fits a model and cross-validates kriging.

:::{admonition} What this does
:class: greybox
Computes haversine distances, removes a linear trend in latitude and longitude, bins
semivariance with pair counts, fits nugget/sill/range by bounded least squares, and
cross-validates ordinary kriging with a local neighbourhood. Reports the trend, the fitted
parameters, and RMSE against the observed standard deviation.
:::

- Distances are haversine kilometres. A linear trend in latitude and longitude is removed
  before the variogram and reported, because a trend inflates long-lag semivariance and makes
  the fitted sill overstate the variance.
- Model fitting is bounded least squares on nugget, sill and range. A grid search was tried
  first and returned a 900 km range for a planted 150 km field, because the sill was pinned to
  a multiple of the largest binned value.
- Cross-validation uses local kriging (60 nearest neighbours) on a random subset, both
  recorded. Global kriging at 1,679 points is O(n³) per prediction and cannot be
  leave-one-out.
- A nugget above 75 percent of the sill raises a caveat: the variance is mostly unstructured
  at the sampling density, and kriging adds little over the mean.

:::{admonition} Caveat
:class: caveat
A nugget above 75 percent of the sill means the variance is mostly unstructured at the
sampling density, and kriging then adds little over the mean. Report the cross-validation
ratio, not the map: a kriged surface always looks plausible.
:::

The fitted model is exponential or spherical,
$\gamma(h) = c_0 + (c - c_0)\left(1 - e^{-h/a}\right)$, where $c_0$ is the nugget, $c$ the
sill and $a$ the range.

Measured on RMQS Shannon diversity (1,679 samples, 16 km grid): spherical model, range 109 km,
nugget/sill 0.94, cross-validation RMSE 0.275 against an observed SD of 0.303. The conclusion
is that diversity is essentially unstructured at the grid spacing, and a kriged map of it
would be a map of noise with a slight smooth.

## What is deliberately absent

A complex-plane eigenvalue scatter with the circular law. The circular law describes
non-symmetric random matrices; a correlation matrix is symmetric, so its eigenvalues are real
and any circle drawn around them is decoration. Genuine May stability needs a directed
interaction matrix, which co-occurrence data do not identify. The earlier version of that
figure also had a 280-valued rightmost eigenvalue squashing the other 132 into the axis, which
made it unreadable as well as inapplicable.

INLA/SPDE is documented as a planned extension: the model is written and the packages are
installed, but the bundled binary requires a newer glibc than the compute nodes provide, so a
source build is the remaining step. Until that runs, the variogram is the spatial answer of
record.
