# Version history

Each entry gives the change and the reason. The full list is in `CHANGELOG.md` at the repository root.

## Unreleased

- The figure set moved into the package. A release writes its own SVG panels.
- `ampflow analyse` runs every applicable analysis, then the post-release QC, then writes the report and the panels.
- `ampflow qc-release` runs the post-release QC on an existing release. It works on releases built before the check.
- A PERMANOVA analysis reports R2 and p for each grouping factor against Aitchison, Bray-Curtis and Jaccard. The analysis also permutes within a preparation batch.
- The release marks method groups whose features have no phylum, and leaves them out of the downloads and the analyses.
- QC records the trim decision on every path, the read source for each run, and the quality of the trimmed output.
- The release carries `tables/sample_index.tsv` so that a count row can be tied to a sample.

## Earlier

See `CHANGELOG.md` for the releases before this page was added.
