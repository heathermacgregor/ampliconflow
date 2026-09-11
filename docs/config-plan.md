# Configuration, presets and warnings

Goal: a user can customize everything if they want to, get a sane default without asking,
and be warned when a choice will quietly degrade the output. Nothing is hidden and nothing
changes behaviour behind the user's back.

## Precedence

Lowest to highest; each layer overrides the one above it:

1. **Built-in defaults** - the shipped `balanced` values in `config.Settings`.
2. **Preset** - a named bundle (`--preset`, or `preset` in the config file). `auto` reads
   the machine and picks a fitting preset; it is the default.
3. **Config file** - a TOML file; its `settings` table overrides the preset key by key, so
   a preset can be the base and single values tweaked on top.
4. **Environment** - `AMPLICONFLOW_<FIELD>` for any setting, plus `AMPLICONFLOW_ROOT`,
   `AMPLICONFLOW_TMP_DIR`, `AMPLICONFLOW_CONFIG`, `AMPLICONFLOW_PRESET`.
5. **CLI flags** - always win.

A CLI flag left at its default falls through to the resolved config; a flag actually typed
overrides it. `ampflow config show` prints the resolved values and the file that was read.

## Config file

Location, first found wins: `--config PATH`, else `$AMPLICONFLOW_CONFIG`, else
`$XDG_CONFIG_HOME/ampliconflow/config.toml` (`~/.config/ampliconflow/config.toml`). An
absent file is not an error.

```toml
preset = "balanced"

[settings]
max_reads = 5000
threads = 4
min_feature_size = 5
taxonomy_ref = "/refs/GSR_full_sintax.udb"
```

## Presets

| preset | quality | what it changes |
|---|---|---|
| `auto` | from the chosen preset | reads the machine, picks one, sets threads |
| `balanced` | good | the shipped defaults; changes nothing |
| `fast` | reduced | less sampling, coarser features (warns) |
| `thorough` | good | deep sampling, rare features kept; heavier |
| `small-machine` | good | one thread, shallower sampling |

`auto` uses `resources.detect()` (cores, `/proc/meminfo`) and `suggest_preset`:
two cores or under 8 GiB -> `small-machine`; eight or more cores and 16 GiB+ -> `thorough`;
otherwise `balanced`. `suggest_threads` leaves a core and caps at 8. `ampflow config
suggest` prints the reasoning; `ampflow config presets` lists them.

## Warnings

`advice.warnings_for(settings, machine)` returns `(code, level, message)` for options that
trade quality away: too few reads sampled, non-16S allowed to pass, heavy PhiX tolerated,
trim disabled, the feature floor raised, no taxonomy reference, low sintax cutoff, more
threads than cores, and so on. They are printed to stderr by `run`. `--strict` refuses to
run when any warning fires; `--no-warnings` silences them. Warnings never change what the
pipeline does by itself; they only inform and gate under `--strict`.

## Paths

- **Output**: one parent directory, `--out`. The pipeline organises its own products under
  it (`qc/`, `trimmed/`, `merged/`, `denoise/`, `cluster/`, `taxonomy/`, `table/`,
  `manifest.json`, `footprint.json`). The internal layout is not a knob: it is the
  contract the reader (`status`, the web release) depends on.
- **Reads in**: the positional `target`, or `--reads DIR`, or `--samplesheet FILE`. A
  samplesheet is TSV/CSV with loosely matched headers (`sample`/`sample_id`, `r1`/`read1`,
  `r2`/`read2`, `study`), paths relative to the sheet, and a missing file or column that
  names the offending line.
- **Every command names its own I/O**: `run --out`, `trim <src> <dst>`, `merge r1 r2 --out`,
  `publish --out`, `qc <fastq...>`, `status <run-dir>`. No command guesses a location.

## Deliberately not customizable

Curation, per Rue: the internal run layout, the parquet+zstd storage format, the samplesheet
header synonyms, and the manifest schema. These are interface contracts, not knobs.

## Status (2026-09-11)

Done: config file and precedence; presets incl. machine-aware `auto`; the warning engine and
`--strict`/`--no-warnings`; full pass-through of QC, gate, trim, merge and engine knobs into
`run`; the samplesheet input; `ampflow config show|presets|suggest`; the global `--json`
output on `run`/`status`/`config show`; `--table-format parquet|csv|tsv`; per-sample
parallelism with `--jobs`; and the disk metadata cache (`cache.py`, wired into the ENA
source, managed with `ampflow cache [--clear]`).

Still open: nothing in this plan. SRA ingest and the downstream `analyze` layer remain
separate milestones (P3/P5).
