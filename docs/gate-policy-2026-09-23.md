# Sample-level QC policy (2026-09-23)

Rue's call: do not let in low quality or non-16S samples, drop bad **samples**, never split
a study spuriously, and carry QC statistics into the sample metadata.

## Decision

The gate decides per sample. A study is never blocked or split for a sample-level reason.

Drop the sample when:

- the 16S identity call is `not_16S` (fail)
- reads examined are below `min_reads`
- the median read is longer than **its own method group's** fragment ceiling, meaning the
  region call and the reads disagree (this is the old "multi-region" blocker)
- PhiX contamination is above `phix_fail` (fail)

Keep the sample, with a warning, when:

- reads are shorter than the band floor (single-end reads are shorter than their amplicon)
- Q30 is low, N rate is high, adapter read-through, poly-G signature, trimmed primer state

Consequences:

- There is no global amplicon band any more. Each sample is judged against the band of the
  method group it belongs to, so a study with two real cohorts no longer produces one
  impossible band. That removes the `multi-region: no single band fits every run` block.
- A study is blocked **only** when every one of its samples is dropped, and then the reason
  is the union of the sample reasons.
- Dropped samples are reported per study and per check, so a pruned study is visible rather
  than silent.

## Implemented

- `qc/gate.py`: `Check.drop` flag, `disposition(result) -> (keep|drop, reason)`,
  `study_summary(dispositions) -> {samples, kept, dropped, dropped_by_check, study_blocked}`
- `tests/test_sample_disposition.py`: 7 cases, including a two-method-group study that is
  pruned rather than split.

## Next, in order

1. Write the QC statistics into the sample metadata (`publish/release.py`, `samples.parquet`):
   reads_examined, length_median, length_min, length_max, n_rate, q30_rate, mean_quality,
   identity_call, identity_method, identity_rate, primer_state, phix_rate, adapter_worst_rate,
   poly_g_rate, region, method_group, disposition, disposition_reason.
2. Batch worker on LRC: apply `disposition` per sample, drop the drops, requeue nothing on
   this ground, continue the study, and record the per-study dropped counts.
