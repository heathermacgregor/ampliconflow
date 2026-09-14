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
| 16S processing core (QC, trim, merge, ASV, taxonomy) | **keep**, re-evaluate | ampliseq (Nextflow), QIIME 2 + DADA2 | ampliseq is the standard and more rigorous, but it is a multi-GB conda/container stack per run; ours is one binary (vsearch) and already runs at cluster scale. Adopt only if DADA2-grade rigour or containerised reproducibility becomes a requirement. |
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
