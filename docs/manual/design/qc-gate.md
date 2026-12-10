# The QC gate

The gate decides whether a run is fit to process, and it decides per sample inside a study
where it can. Its thresholds are settings, so a run records the values it used.

| Rule | Threshold | Why |
| --- | --- | --- |
| `min_reads` | 100 | below this there is not enough data to judge primers or build features |
| `min_marker_rate` | 0.5 | at least half the sampled reads should look like the declared marker |
| `phix_fail` | 0.01 | more than 1% PhiX means the run is a spike-in mix, not a sample |
| `adapter_warn` | 0.05 | adapter read-through above 5% is a warning; it stays blocking at release |
| `q30_warn` | 0.70 | below 70% Q30 the quality is too low for the feature stages |
| `n_rate_warn` | 0.01 | more than 1% ambiguous bases indicates a demultiplex or chemistry problem |

## Failing a study versus excluding a sample

The gate excludes a sample when its own region call is confident and its reads contradict
it. It does not fail the study on a cohort label. That distinction came from review: a
cohort label was an artifact in 13 of 40 audited studies, so blocking the study on it kept
71 studies out for a reason that did not hold at sample level.

Adapter read-through is different: it is a correctness signal, not a length guess, so it
remains blocking at release.

## Why the thresholds are settings

A hard-coded threshold cannot be argued with, and different marker regions have different
tolerances. Making each one a setting means `ampflow config show` prints the value that was
used, and the provenance entry can name it. A threshold changed for one study stays visible
in that study's record rather than silently becoming the new normal.
