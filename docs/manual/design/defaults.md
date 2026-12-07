# Defaults and why they are what they are

The shipped defaults are the `balanced` preset. A preset names only what it changes, so the
table below is also the definition of `balanced`.

| Setting | Default | Reason |
| --- | --- | --- |
| `max_reads` | 2,000 | enough reads to judge primers, quality and length on a run without reading a whole file |
| `min_feature_size` | 8 | a feature seen fewer than 8 times is close to the error floor of a short-read run; lowering it grows the table with singletons |
| `sintax_cutoff` | 0.80 | the bootstrap below which a SINTAX call is not reported as a call |
| `cluster_identity` | 0.97 | the conventional species proxy for the OTU path, used only when the OTU path is chosen |
| `merge_min_overlap` | 10 | shorter overlaps merge ambiguous pairs; 10 is the smallest overlap that still constrains the join |
| `do_trim`, `do_merge` | on | primers in the read corrupt the feature table and the merge, so both run unless explicitly turned off |
| `max_ee`, `min_quality` | off | quality trimming changes the length distribution and the error model; it is opt-in so the default is reproducible across studies |
| `table_format` | parquet | the release writer reads one format, and parquet preserves integer counts without a text round trip |
| `threads` | 2 | the shared cluster default; presets and Slurm raise it |
| `jobs` | 1 | one run at a time unless the machine says otherwise, so a default run cannot swamp a login node |

## Sampling is not table depth

`max_reads` bounds QC sampling only. `table_max_reads` bounds the table and is unset by
default, meaning every read. The two are separate because truncating the table is a head
slice, not a subsample: silently capping the table would change the counts while the
documentation still claimed full-depth counting.

## Presets that trade quality for speed

`fast` lowers sampling to 500 and raises the feature floor to 20, and says `quality:
reduced` in its own definition. It exists for a first look at many studies, not for a
release. `thorough` does the opposite: 20,000 sampled reads, a 4-read floor, and a 150 bp
QC window, which costs time and keeps rare features.

`small-machine` sets one thread and 1,000 sampled reads. It is the only preset that exists
for a resource limit rather than a scientific trade.
