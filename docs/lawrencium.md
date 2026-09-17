# Running the pipeline on Lawrencium (LBNL)

The batch is embarrassingly parallel: `ampflow batch emit` writes a study list, a worker
script and a Slurm submit script. Nothing in the code talks to Slurm, so the same three
files run on Lawrencium, on another cluster, or locally (edit the `#SBATCH` header).

## What the cluster needs (fill these in once)

| Item | Where it goes | Note |
|---|---|---|
| The code | `~/amplicon/ampliconflow` | `git clone` the repo. Lawrencium login nodes have outbound internet. |
| A conda env named `ampliconflow` | `<conda prefix>` | Python 3.12, the package installed editable **with `[publish]`** (that brings `pyarrow`, needed for the parquet table and `publish`), **and `vsearch`** in the same env. |
| `vsearch` | in the env | `conda install -c bioconda vsearch` (or `module load` it, and pass `--module`). |
| A partition | `--partition` | Ask the cluster docs / staff. Omit it and Slurm's default applies. |
| Compute-node internet | must be tested | The worker **downloads FASTQ from ENA**. If compute nodes have no egress, `--download` fails; test with one small study first. |

## The private repo needs a deploy key

The repo is private, so a bare `git clone` fails with `Permission denied (publickey)` until
this machine's SSH key is added to it as a **read-only deploy key**. One time:

1. On a login node run `bash tools/lawrencium-github-key.sh`; it makes `~/.ssh/id_ed25519`
   if absent and prints the public key.
2. Send that one line to Clade, who adds it to the repo.
3. Re-run the setup script.

## One-time setup (paste this into a file, run it on a login node)

See `tools/lawrencium-setup.sh` in the repo. It clones the code, creates the env, installs
the package and `vsearch`, and prints a version so you know it worked.

## Emit the batch

```bash
cd ~/amplicon/ampliconflow
ampflow batch emit studies.txt \
  --out ~/amplicon/batch \
  --runs-root ~/amplicon/runs \
  --releases-root ~/amplicon/releases \
  --activate ~/miniconda3 \
  --engine vsearch --threads 8 --jobs 8 \
  --time 48:00:00
# then, after reading the header:
sbatch ~/amplicon/batch/submit.sh
```

`emit` writes:

- `studies.txt` - one accession per line.
- `worker.sh` - one array task per study: skip if a release exists, lock, `run --download`,
  `publish`, then remove the run directory.
- `submit.sh` - the `#SBATCH` header you adjust (partition, time, array concurrency).

The worker's per-task resources are `--cpus-per-task = threads * jobs`.

## Honest limits

- One study per task; a study with many runs is one long task. Split it by raising `--jobs`.
- The worker deletes the run directory after publishing, so the release is the only copy:
  point `--releases-root` at durable NFS, not at scratch.
- There is no retry in the worker. A failed task is visible in `logs/` and can be re-run by
  resubmitting that array index (`sbatch --array=N submit.sh`).

## A publication-grade ASV run (DADA2)

`docs/build-vs-adopt.md` makes DADA2 the ASV standard, and the default engine is vsearch
(UNOISE3), which is defensible but not the bar a meta-analysis collection has to clear.
DADA2 is R; the pipeline runs it through `AMPFLOW_DADA2_RSCRIPT`, a path to an `Rscript`
with `dada2` installed (the container path needs a working runtime, which thar does not
have).

`lawrencium-setup.sh` builds a `dada2` conda env (`bioconductor-dada2`) and prints the
Rscript path. Skip it with `SKIP_DADA2=1`; give it another name with `DADA2_ENV`.

The batch carries the path into each array task, so the worker finds the engine without a
module load:

```bash
ENGINE=dada2 bash tools/lawrencium-run-all.sh          # emits with --engine dada2
```

`lawrencium-run-batch.sh` auto-detects `$CONDA_BASE/envs/dada2/bin/Rscript`; set
`DADA2_RSCRIPT` to override. For a custom env: `DADA2_ENV=dada2-r43`.

Notes:
- One DADA2 task is heavier than the vsearch path; raise `--mem` and `--time` if a study
  is large.
- If no Rscript is found, the emitter omits the export and a `--engine dada2` task fails
  with an actionable `EngineNotAvailable`, not a silent vsearch fallback.

## Throughput knobs and what to expect

`emit` caps the job array at **24 concurrent tasks** (`DEFAULT_CONCURRENCY` in `batch.py`);
pass `CONCURRENCY=N` to `lawrencium-run-batch.sh` or `--concurrency N` to `emit` to change it.
Per task: `#SBATCH --cpus-per-task = THREADS * JOBS` (default 8 * 8 = 64) and `MEM` (64G),
with `WALLTIME` (48h; 24h tasks hit the wall on the long tail). One task is one study and
all of its runs.

Where the time goes (measured 2026-09-14): the QC/trim stage was the bottleneck and is now
2.5-3.4x faster after the primer-matcher fix (PERF-1). The QC checkers sample at most 2,000
reads per file, but **trimming processes the full depth** (the table is built from full
reads), so a task's cost scales with the study's total reads, not its sample count.

A rough planning number: ~10s per 2,000 reads of unique 16S on one core after the fix, i.e.
on the order of 1-3 hours for a study in the hundreds of samples at 16 CPUs (fewer at 64). The release-01
list (772 studies, median 87 samples, p75 192) at 24 concurrent is **roughly 1-3 days of
wall time** on lr8, queue permitting. Raise `CONCURRENCY` while the QoS allows more running
jobs; lower it when the partition is busy. The worker skips a study that is already released,
so a second submission only picks up what is missing.

`lawrencium-go.sh` orders the list before `emit`: by `read_count`, low to high, from `tools/study-costs.tsv`, so the cheapest studies take the first array tasks and the long ones the last. `SORT=0` keeps the list order and `SORT_KEY=base_count` (or `sample_count`, `run_count`) orders by another column.
