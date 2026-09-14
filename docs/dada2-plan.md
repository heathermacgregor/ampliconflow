# Plan: the DADA2 ASV backend (EN-1)

Status: draft, 2026-09-14. Author: Clade.
Decision taken: wrap a **standalone DADA2 image** (not the QIIME 2 image). Smaller,
cleaner, one responsibility; the reference tooling QIIME 2 carries is not needed yet.

## Why the current shape does not fit

`features.run_feature_stages` is vsearch-shaped: per-sample dereplication to uniques, a
pooled UNOISE3/identity cluster to centroids, then a per-sample `usearch_global` map to
counts. The `Vsearch` backend exposes exactly those verbs (`dereplicate`, `unoise`,
`cluster`, `map_reads`, `taxonomy`).

DADA2 does not decompose that way. One call chain per sample produces denoised ASVs and
their abundances: `filterAndTrim -> derepFastq -> learnErrors -> dada -> mergePairs`, and
then one study-level step makes and cleans the table: `makeSequenceTable ->
removeBimeraDenovo`. There is no separate "cluster" and no per-sample map-back; the table
is the denoiser's output.

So the engine, not the loop, must own denoise -> table for the ASV path.

## Design

**As implemented (2026-09-14, `bb012d3`):** the vsearch stage loop is left byte-identical
and `run_feature_stages` dispatches `--engine dada2` to a parallel `_run_dada2` path that
shares the shell (resume, manifest fields, footprint, `--keep-intermediates`, taxonomy via
vsearch sintax). That is smaller and safer than relocating the working vsearch code; the
full `FeaturePlan` split below stays the target if a third engine arrives.


Split `run_feature_stages` into an engine "plan". The shared shell (reference resolution,
the manifest fields, the footprint, resume-from-count-table, `--keep-intermediates`) stays;
the four stage bodies move behind a thin interface:

```python
class FeaturePlan(Protocol):
    name: str
    def version(self) -> str | None: ...
    def features(self, samples: Mapping[str, Path], out: Path) -> Path: ...   # ASV/OTU FASTA
    def table(self, samples: Mapping[str, Path], out: Path, features: Path) -> Path: ...  # counts
    def taxonomy(self, features: Path, reference: Path, out: Path) -> Path: ...
```

Two implementations:

- **vsearch plan** (`engines/vsearch.py`, unchanged behaviour): derep -> unoise/cluster ->
  pooled centroids -> per-sample `usearch_global` -> counts. Taxonomy by sintax.
- **dada2 plan** (`engines/dada2.py`, new): per-sample `filterAndTrim -> dada ->
  mergePairs` (paired) or `dada` (single), then `makeSequenceTable` and
  `removeBimeraDenovo` to the ASV FASTA and the counts. Taxonomy by sintax (reuse vsearch;
  DADA2 `assignTaxonomy` is a later option).

The counts step for dada2 is the sequence table itself, transposed to the contract
(`feature_index`, `sample_index`, `count`). No `usearch_global` round trip.

## The container

- Image `ampliconflow-dada2`: `rocker/r-ver` pinned, plus `dada2` and `Biostrings` from
  Bioconductor, built once and tagged with the DADA2 version.
- Engine binary: `podman` on thar (present), `docker` elsewhere. Runtime is a config value.
- Version probe: `Rscript -e "cat(as.character(packageVersion('dada2')))"` inside the
  image; the image **digest** goes into `tool_versions`, the package version into
  `engine_version`.
- No image and no runtime = `EngineNotAvailable` with an actionable message (build the
  image, or use `--engine vsearch`).

**Fallback (2026-09-14, as implemented):** rootless podman on thar cannot unpack images
(no usable subuid/subgid for macgregor; `pivot_root` and `lchown` failures), so the backend
also runs a **direct Rscript** with dada2 when `AMPFLOW_DADA2_RSCRIPT` is set, pointing at a
conda env built with `mamba create -n dada2 -c conda-forge -c bioconda bioconductor-dada2`.
No image and no digest then; `tool_versions` records the env's dada2 version instead. The
container path stays for hosts whose rootless container storage works.

## Provenance

`processing.engine = "dada2"`, `engine_version = <dada2 version>`,
`tool_versions.container = <image digest>`. The reference and its hash are recorded as
today. A release made by dada2 is therefore distinguishable from one made by vsearch, and
the quality gate's `engine_recorded` check still holds.

## Acceptance

- `ampflow run --engine dada2` on a fixture on thar (niced, threads capped) produces the
  same table contract as vsearch, with the manifest naming the image digest and the DADA2
  version.
- The ASV count from dada2 is materially lower than UNOISE3 on the same fixture (the
  expected effect of error-model denoising); record both numbers in the run note, do not
  assert a specific ratio.
- `--engine dada2` with no image raises `EngineNotAvailable` with the build hint.
- CI: the plan is exercised with a fake runner, asserting the container argv and the
  stage wiring, never the binary.

## Non-goals

- Removing the vsearch ASV path. It stays for comparison and for hosts without a runtime.
- `assignTaxonomy`. Sintax over the ASV FASTA is enough for v1; revisit if a reviewer asks.
- Adding a container runtime to CI.
