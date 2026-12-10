# Engines: DADA2 and vsearch

Two engines can build the feature table. They are not interchangeable, and the run records
which one produced the table.

## DADA2

`--engine dada2 --dada2-rscript /path/to/Rscript`

DADA2 models sequencing error from the quality scores and resolves exact amplicon sequence
variants. It is the right engine for Illumina amplicon data with per-base quality strings.

What it needs:

- FASTQ with a quality string on every record
- reads at a length the error model can use
- abundance information, so a dereplicated sequence is not silently one copy

If the input is FASTA, DADA2 cannot model error, because there is no quality to model. A
run should refuse rather than fabricate qualities: a flat Q40 string makes the error model
meaningless and the counts fictive, and the release would then claim DADA2 produced them.

## vsearch

`--engine vsearch`

The vsearch path maps reads against a reference with `usearch_global` and keeps reads that
align at the configured identity. It has no error model, so it has no equivalent of DADA2's
quality-based filtering, and it is honest to describe its output as OTUs at an identity
threshold rather than as ASVs.

It accepts reads without quality strings, which is what makes it usable on deposited FASTA.
That tolerance is also its limit: on a dataset with real qualities, DADA2 is the better
choice, and the engine is recorded so a reader can see which was used.

## 454 and other non-Illumina amplicons

DADA2 was designed for substitution-dominated Illumina error. Roche 454 and Ion Torrent
produce homopolymer length errors, which DADA2 does not model. Deposit-era 454 data often
arrives as FASTA with no qualities at all. For that data the defensible options are the
author's own OTU table, or a 454-specific denoiser, not DADA2 with invented qualities.

The `ampflow platform` stage exists partly to catch this: a study labelled Illumina whose
reads are 300-600 bp with wide spread and 454 headers is flagged before an engine is
chosen.

## Why both remain

The archive is mixed. Removing the vsearch path would make every quality-free deposit
unprocessable; removing DADA2 would give up the exact-variant table on the studies that
support it. The engine is a recorded parameter, not a hidden global.
