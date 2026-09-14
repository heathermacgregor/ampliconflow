# Build vs adopt

Criterion: **adopt a maintained tool when it is better and not bloated.** A heavyweight
runtime pulled in for one function is not worth it in a pipeline that has to run 869 studies
on a shared cluster. Keep bespoke code where the value *is* the glue, the coverage
heuristics, or the release contract.

Product goal: the site is a **harmonized collection of public amplicon datasets**, released
post-MicrobeAtlas, that a third party can combine for meta-analysis. It is not a new portal
for browsing, and it is not a new denoiser. The differentiators are **harmonization** and
**paper linkage**, which is where a raw collection of processed runs falls short.

## Decisions

| Component | Decision | Tool | Why |
|---|---|---|---|
| 16S denoising (ASVs) | **adopt** | DADA2, run from a container (its own image, or the QIIME 2 one) | quality first: DADA2's error-model denoising is the field standard for ASVs, and a collection meant for meta-analysis has to clear that bar. The bloat is one image, not a dependency tree, and it replaces only our denoise/cluster step. |
| Orchestration (Slurm array) | **keep** | Nextflow, Snakemake | both add a runtime for retries/resumption/provenance we have not needed yet. Revisit the day resumption matters. |
| Paper and supplement text | **adopt (optional extra)** | GROBID; keep pypdf/pdfminer as fallback | GROBID is the standard for PDF to structured text and beats our header heuristic by a wide margin. One offline container is acceptable bloat, and it stays optional. |
| Publication linkage | **keep** | Europe PMC, OpenAlex, Unpaywall, Crossref, NCBI elink, DataCite | every source is existing; only the accession-text search and the organization confirmation are ours. |
| Site data querying | **adopt** | Datasette + DuckDB (parquet) | light, pure Python, and gives query, search and a UI over the exact tables we publish, instead of bespoke client-side filtering. |
| Exchange format for meta-analysis | **adopt** | BIOM v2.1 + taxonomy TSV; QIIME 2-importable | the lingua franca of amplicon meta-analysis (QIIME 2, phyloseq, mothur). Parquet is our store; BIOM is the export that makes a release usable elsewhere. |
| Provenance | **keep, extend** | RO-Crate (JSON-LD) alongside PROVENANCE.md | RO-Crate is the standard wrapper for a workflow run; our ledger is the human view and the raw store the evidence. |
| Reference curation | **keep fetching, adopt definitions** | RESCRIPt (QIIME 2) | we keep the raw-first fetch and provenance; we take the reference *definitions* rather than the plugin, which would drag QIIME 2 in. |
| Browsing portal | **do not rebuild** | MGnify (EBI), MicrobeAtlas | MGnify already browses processed amplicon data. We add the curated, paper-linked, harmonized layer on top. |
| Citable versioning | **adopt** | Zenodo (DOI), HF Datasets, PyPI | free, standard, no code. |
| Auth, analytics, hosting | **adopt** | Cloudflare Pages + Access + Web Analytics | free, no cookie banner, and Access gives the "who". |

## Quality first

Harmonization over poor numbers is worse than useless: it produces confident cross-study
conclusions from data that should not have been combined. Quality is the constraint, so the
adopt test is **"materially better in quality, and the bloat is tolerable"**, not merely
"better and light".

What that changes, concretely:

- **Denoising biases every feature.** DADA2's error-model denoising is the ASV standard and
  the method a reviewer will ask for; `vsearch --unoise3` is defensible but not it. Adopt
  DADA2 from a container, and keep our thin layers (ingest, coverage, linkage, contract)
  around it. `vsearch` stays for the steps it is good at (clustering for OTU mode, taxonomy
  assignment, the alignment identity check).
- **The reference is a quality decision, not a convenience.** One versioned SILVA/GTDB build,
  recorded with its hash, beats a per-region reference that changes the labels between
  releases. A subregion reference (GSR) is fine for a targeted call, but a release that
  claims comparability needs one common reference.
- **A release has to clear a stated bar**, not merely run: per-run 16S identity confirmed,
  a minimum merged/kept rate, a minimum reads-per-sample, no PhiX/adapter contamination
  over threshold, a non-empty table, and the denoiser, reference and parameters recorded.
  Most of that already exists (`qc_passed`, `identity`, `processing`); what is missing is a
  single **release-level** pass/fail that a consumer can trust at a glance.
- **Depth matters.** The 2,000-read cap is for QC, and the table is built from full reads
  (`--table-reads full`); keep it that way, and report reads per sample so a consumer can
  drop shallow samples with a rule rather than a guess.

## The two user-facing surfaces

"Better and not bloated" is not only about the cluster. Two things are products in their own
right, and both have to stay pleasant to use:

- **The Python package is a first-class deliverable.** `pip install ampliconflow`, a small
  dependency set, a clear CLI, honest errors, and docs a newcomer can follow. This is the
  reason to prefer a single binary over a multi-GB stack, and the reason to keep the core
  (vsearch, dnaio) rather than absorb QIIME 2's dependency tree.
- **The site is a browser that visualizes well, and it hosts the releases.** Browsing and
  charts are the entry point; the download of a full, complete release is the point. So the
  visualization layer (Datasette/DuckDB for querying, plus the site's own charts) and the
  data store (HF, later a citable snapshot) are one product, not two.

## Harmonization: the reason to exist

A pile of processed 16S runs is not a dataset collection. To be combinable it needs:

1. **Method groups per run** (done): region, primers, platform. Runs in different groups are
   not directly comparable, and the release now says so (`method_group`, `summary.cohorts`).
2. **One taxonomy reference, versioned** (in progress): every release names the reference and
   its hash, so labels can be reconciled rather than mixed silently.
3. **A common sample vocabulary** (to do): map sample metadata to a controlled, MIxS-lite set
   (environment, material, depth, date, coordinates) so a query means the same thing across
   studies.
4. **Features keyed by sequence** (done): a feature carries its sequence and a sequence hash,
   so the same organism is the same identifier across studies even when the ASV labels differ.
5. **An export the analysis tools read** (to do): BIOM v2.1 plus taxonomy, so a release can be
   loaded into QIIME 2, phyloseq or `mia`/TreeSummarizedExperiment directly.

Point 4 is the quiet advantage: a collection that shares feature identity and method groups
is what makes cross-study comparison honest. That, plus the paper linkage, is what the
post-MicrobeAtlas release is for.
