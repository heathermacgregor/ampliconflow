# Configuration

Settings resolve in four layers, lowest first:

1. built-in defaults, which are the `balanced` preset
2. a named preset: `auto`, `balanced`, `fast`, `thorough`, `small-machine`
3. a TOML file, `$XDG_CONFIG_HOME/ampliconflow/config.toml` by default
4. environment variables, then command-line flags

`ampflow config show` prints the resolved value of every setting and the layer it came
from. Nothing is hidden behind a default that cannot be inspected.

## Presets

| Preset | What it changes |
| --- | --- |
| `balanced` | shipped defaults: 2,000 reads sampled, 8-read feature floor, ASV table |
| `fast` | 500 reads sampled, 50 bp QC window, 20-read floor, 0.70 SINTAX cutoff |
| `thorough` | 20,000 reads sampled, 150 bp QC window, 4-read floor |
| `small-machine` | 1,000 reads sampled, one thread |
| `auto` | reads the machine, picks a preset, sets threads from the allocation |

Under Slurm, `auto` sizes threads and parallel runs from `SLURM_CPUS_ON_NODE`, not from the
node's full core count, so a job never oversubscribes the cpus it was given.

## Environment variables

| Variable | Meaning |
| --- | --- |
| `AMPLICONFLOW_ROOT` | state root; releases, refs and cache live under it |
| `AMPLICONFLOW_CONFIG` | config file path |
| `AMPLICONFLOW_PRESET` | preset name |
| `AMPLICONFLOW_TMP_DIR` | scratch directory |
| `SLURM_TMPDIR` | scratch directory on a compute node, when `AMPLICONFLOW_TMP_DIR` is unset |

Every setting also has an `AMPLICONFLOW_`-prefixed environment form.

## The settings that matter most

| Setting | Default | Effect |
| --- | --- | --- |
| `max_reads` | 2000 | reads sampled per run for QC; not a table cap |
| `table_max_reads` | unset | reads written for the table; unset means every read |
| `min_feature_size` | 8 | features below this many reads are dropped |
| `sintax_cutoff` | 0.80 | minimum SINTAX bootstrap for a taxonomic call |
| `cluster_identity` | 0.97 | identity for the OTU path |
| `merge_min_overlap` | 10 | minimum overlap for a pair to merge |
| `max_ee` | unset | expected-error cap; off unless asked |
| `min_quality` | unset | 3' Phred floor; off unless asked |
| `threads` | 2 | threads per engine call |
| `jobs` | 1 | runs processed in parallel |

QC sampling and table depth are separate on purpose. Truncating the table is a head slice,
not a subsample, so `max_reads` must not silently shorten the table.
