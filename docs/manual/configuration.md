# Configuration

The pipeline resolves a setting in four layers. The last layer wins.

1. The built-in defaults. These are the `balanced` preset.
2. A named preset: `auto`, `balanced`, `fast`, `thorough` or `small-machine`.
3. A TOML file. The default path is `$XDG_CONFIG_HOME/ampliconflow/config.toml`.
4. Environment variables. Command-line flags override them.

`ampflow config show` prints the value of each setting and the layer it came from. Every default is visible.

## Presets

| Preset | What it changes |
| --- | --- |
| `balanced` | the shipped defaults: 2,000 reads sampled, a feature floor of 8 reads, ASV table |
| `fast` | 500 reads sampled, a 50 bp QC window, a feature floor of 20 reads, SINTAX cutoff 0.70 |
| `thorough` | 20,000 reads sampled, a 150 bp QC window, a feature floor of 4 reads |
| `small-machine` | 1,000 reads sampled, one thread |
| `auto` | reads the machine, selects a preset, and sets the threads from the allocation |

Under Slurm, `auto` sets the threads and the number of parallel runs from `SLURM_CPUS_ON_NODE`. It does not use the full core count of the node. A job does not use more CPUs than it was given.

## Environment variables

| Variable | Meaning |
| --- | --- |
| `AMPLICONFLOW_ROOT` | the state root. The releases, the references and the cache are under it. |
| `AMPLICONFLOW_CONFIG` | the path of the config file |
| `AMPLICONFLOW_PRESET` | the preset name |
| `AMPLICONFLOW_TMP_DIR` | the scratch directory |
| `SLURM_TMPDIR` | the scratch directory on a compute node, when `AMPLICONFLOW_TMP_DIR` is not set |

Each setting also has an environment form with the `AMPLICONFLOW_` prefix.

## The settings that matter most

| Setting | Default | Effect |
| --- | --- | --- |
| `max_reads` | 2000 | the number of reads sampled for QC in each run. This is not a table cap. |
| `table_max_reads` | unset | the number of reads written to the table. Unset means all reads. |
| `min_feature_size` | 8 | features below this number of reads are dropped |
| `sintax_cutoff` | 0.80 | the minimum SINTAX bootstrap value for a taxonomic call |
| `cluster_identity` | 0.97 | the identity for the OTU path |
| `merge_min_overlap` | 10 | the minimum overlap for a pair to merge |
| `max_ee` | unset | the expected-error cap. Off unless you set it. |
| `min_quality` | unset | the Phred floor at the 3' end. Off unless you set it. |
| `threads` | 2 | the threads for each engine call |
| `jobs` | 1 | the number of runs processed at the same time |

QC sampling and table depth are separate on purpose. The pipeline makes the table shorter by a head slice, not by a subsample. `max_reads` must not change the table depth without a message.

```{dropdown} Design decision: why the defaults have these values
The shipped defaults are the `balanced` preset. A preset names only the values that it changes. The table below also gives the definition of `balanced`.

| Setting | Default | Reason |
| --- | --- | --- |
| `max_reads` | 2,000 | Enough reads to judge the primers, the quality and the length of a run. The pipeline does not read the whole file. |
| `min_feature_size` | 8 | A feature seen fewer than 8 times is near the error floor of a short-read run. A lower value grows the table with singleton noise. |
| `sintax_cutoff` | 0.80 | The bootstrap value below which the pipeline does not report a SINTAX call as a call. |
| `cluster_identity` | 0.97 | The usual species proxy for the OTU path. The pipeline uses it only when you select the OTU path. |
| `merge_min_overlap` | 10 | A shorter overlap merges ambiguous pairs. 10 is the smallest overlap that still constrains the join. |
| `do_trim`, `do_merge` | on | A primer in the read corrupts the feature table and the merge. Both stages run unless you turn them off. |
| `max_ee`, `min_quality` | off | Quality trimming changes the length distribution and the error model. It is opt-in, so the default is reproducible across studies. |
| `table_format` | parquet | The release writer reads one format. Parquet keeps integer counts without a text round trip. |
| `threads` | 2 | The default for the shared cluster. The presets and Slurm can raise it. |
| `jobs` | 1 | One run at a time unless the machine says otherwise. A default run cannot overload a login node. |

#### Sampling is not table depth

`max_reads` limits the QC sample only. `table_max_reads` limits the table. By default `table_max_reads` is unset, which means all reads.

The two settings are separate. A shorter table uses a head slice, not a subsample. A silent table cap would change the counts while the documentation still said that the counts use all reads.

#### Presets that trade quality for speed

`fast` lowers the sample to 500 reads and raises the feature floor to 20. Its definition includes `quality: reduced`. Use it for a first look at many studies. Do not use it for a release.

`thorough` does the opposite: 20,000 sampled reads, a feature floor of 4 reads and a 150 bp QC window. It costs time and keeps rare features.

`small-machine` sets one thread and 1,000 sampled reads. It is the only preset for a resource limit. The other presets make a scientific trade.
```
