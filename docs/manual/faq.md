# FAQ

## Why was my study excluded?

The gate decided that the reads do not match the claim. The report gives the rule and the value that broke it. Common rules are the marker identity, the amplicon length and the primer orientation.

An excluded study is not a command failure. `ampflow run` exits with zero when the data were judged unfit, because the command did its work.

## Why is my table smaller than the reads?

The pipeline drops features below `min_feature_size`, which is 8 reads by default. It also applies the prevalence filter before the analyses.

`max_reads` does not cut the table. It sets how many reads are sampled for QC. The table depth is set by `table_reads`, and `full` means every read.

## Why is there no tree?

`ampflow tree` needs `mafft` and `FastTree`. If a tool is missing, the command reports it and the table stays. Install the tool and run the command again, or use `--force` to rebuild an existing tree.

## Why does the report say that an analysis was not run?

Three conditions stop an analysis: fewer than 12 samples, fewer than two levels in the factor, or a level with fewer than three members. The report gives the condition.

A permutation test on a small sample gives a random number with a p-value attached. The pipeline reports the skip instead.

## Why is the smallest p-value 0.001?

With 999 permutations the p-value is `(exceed + 1) / (permutations + 1)`. The smallest possible value is 1/1000. A p-value of 0 would claim more than the test can know, so the pipeline cannot produce one.

Use a higher permutation count through the analysis call when you need a smaller value. The count is recorded with the result, so a p-value always states how many permutations produced it.

## Why do two distances disagree?

Bray-Curtis uses abundance, Jaccard uses presence and absence, and Aitchison uses log-ratios on the composition. A factor that changes the abundance of a few features can separate the samples on one distance and not on another. The disagreement is information. It is not a defect.

## Why are so many features unclassified?

The taxonomy call depends on the reference and on `sintax_cutoff`. The default cutoff is 0.80.

A method group whose features are mostly unassignable is kept in the release as evidence, marked `usable=false`, and left out of the downloads and the analyses. The threshold is less than 20 percent of the features carrying a phylum.

## Why is a figure missing?

`ampflow analyse` names every panel that it cannot draw in the `skipped` list, with the reason. A panel needs its inputs: the grouping column, the counts, or the tree. The report never drops a panel without a message.

## Why did a stage not run again?

The pipeline skips a stage when its products exist. This is how a stopped run resumes without a second download. Use `--force` to run the stage again.

## Which engine should I use?

`--engine dada2` gives exact sequences, which is the better basis for a published ASV table. It needs `Rscript` and the `dada2` package.

`--engine vsearch` needs only the `vsearch` binary and is faster on a large study. It clusters at `cluster_identity`, which is 0.97 by default, so its table holds OTUs and not ASVs.

The run records the engine and its version, so a reader can tell which table they have.

## Why does the PCoA report negative eigenvalues?

A distance matrix that is not Euclidean has negative eigenvalues. Bray-Curtis on a compositional table is not Euclidean. The pipeline counts them and reports them, because a PCoA that hides them misleads the reader about the structure in the first two axes.

## Can I run this on a cluster?

Yes. `ampflow batch emit` writes `studies.txt`, `worker.sh` and `submit.sh` for a list of studies, with one Slurm array task for each study. `--preset auto` sets the threads from the allocation and does not use the full node.

## How do I cite the pipeline?

Cite the software version and the archived data release that you used. `CITATION.cff` at the repository root gives the software record. The release carries its own provenance, so cite the release ID and not only the study accession.
