# Version history

Each entry gives the change and the reason. The full list is in `CHANGELOG.md` at the repository root.

This page records the changes that alter what a release contains or what a number means. It does not record every internal change.

## Unreleased

**Analyses**

- The figure set moved into the package. A release writes its own SVG panels, so a release describes itself without a second repository.
- `ampflow analyse` runs every analysis that applies, then the post-release QC, then writes the report and the panels.
- A PERMANOVA result reports R² and p for each grouping factor against Aitchison, Bray-Curtis and Jaccard. The analysis also permutes within a preparation batch, so batch structure cannot pass as biology.
- One square PCoA panel is written for each beta metric. A single panel hid which distance produced the separation.
- The report marks `qc_` and `run_` columns as diagnostics. A bookkeeping column that explains more than the study factor raises a confounding note.

**QC**

- `ampflow qc-release` runs the post-release QC on an existing release. It reads the release, not the run directory, so it works on releases built before the check existed.
- QC records the trim decision on every path, the read source for each run, and the quality of the trimmed output.
- `not_recorded` is a warning, not a pass. A release built before a field existed says what it cannot answer.

**Release content**

- The release marks method groups whose features have no phylum. It leaves those groups out of the downloads and the analyses, and keeps them in the release as evidence.
- The release carries `tables/sample_index.tsv`, so a count row can be tied to a sample.

**Documentation**

- The manual is four sections: Install, User Guide, API, Examples, and a More section with Getting Started, Glossary, FAQ, About and Version history.
- The theme is pydata-sphinx-theme. The top navbar, the page outline and the More dropdown follow the scikit-learn manual.
- The design notes moved into expandable dropdowns inside the page that they explain.
- The landing page answers the three questions that bring most readers: where to start, how to get a table, and how to analyse a release.
- The guide is grouped as tutorials, how-to guides, reference and explanation. [Why the pipeline works this way](explanation.md) gives the ideas without a command.

- DADA2 truncation is chosen per table, not per run. Runs that agree within 20 percent of their median length take the shortest; runs that disagree by more are left untruncated and each read's own tail is filtered. The decision and the rejected alternatives are recorded in the manifest.
- The manual shows that decision in an expandable block on the pipeline page, and headings inside expandable blocks no longer appear in the page outline.

## 0.1.0

The first tagged release.

- Discovery over ENA and SRA, a gate on the read metadata, trimming and merging, a feature table, and a taxonomy.
- A release contract, with provenance for each value.
- Publication of a release to a static site.

## Earlier

See `CHANGELOG.md` for the changes before this page was added.
