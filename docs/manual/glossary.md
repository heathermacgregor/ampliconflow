# Glossary

Definitions in the sense that this manual uses the words. Where a term has a second common meaning, the entry says so.

```{glossary}
ASV
  Amplicon sequence variant. One exact sequence, after denoising. Two reads with one nucleotide difference are two ASVs.

OTU
  Operational taxonomic unit. A cluster of sequences at an identity threshold, by default 0.97. An ASV is exact and an OTU is a cluster, so the two tables are not interchangeable.

Feature
  One row of the count table: an ASV, an OTU, or a taxonomic group, depending on the table.

Run
  The pipeline products for one accession or one directory of reads. A run directory holds `manifest.json` and `provenance.jsonl`.

Release
  The finished product: tables, sequences, taxonomy, metadata, tree, QC, provenance, manifest and checksums, in the layout that the web contract defines. A release is the unit that you publish and archive.

Manifest
  The JSON file that lists the files of a run or a release, with size and hash, and the summary of the run.

Provenance
  The record of what produced each value: the tool, its version, the parameters, the inputs, the outputs and the time. `provenance.jsonl` holds one entry for each step.

Gate
  The rule set that decides if a sample or a study is fit to process. A study that fails the gate is excluded with the rule and the reason. This is a judgement about the data, not a command error.

Trim
  Removal of primers, adapters and barcode leaders from the reads.

Merge
  Joining the two reads of a pair into one sequence, using their overlap.

Denoise
  Removal of sequencing error from the reads, to produce exact sequences. DADA2 and vsearch do this in different ways.

Feature table
  A matrix of features by samples, with read counts in the cells.

Taxonomy
  The assignment of each feature to a rank in a reference database, from domain to genus or species.

SINTAX
  A taxonomy classifier that reports a bootstrap value with each call. The pipeline compares that value with `sintax_cutoff` and records the call as unassigned below it.

V-region
  A variable region of the 16S rRNA gene, for example V4. A study that reports V4 has one region. A subfragment is a part of a region that a study amplified separately; the pipeline does not split regions on its own.

Alpha diversity
  Diversity within one sample: richness, evenness and dominance.

Beta diversity
  Difference between samples, as a distance.

Bray-Curtis
  A distance on abundance. It counts shared and unshared abundance, and it ignores the features that are absent from both samples.

Jaccard
  A distance on presence and absence. It ignores abundance.

Aitchison
  A distance between compositions: Euclidean distance on centred log-ratio coordinates. It answers a different question from Bray-Curtis, and the two can disagree.

CLR
  Centred log-ratio. Each value is divided by the geometric mean of its sample and then logged. The coordinates of a sample sum to zero. Zeros need replacement before the log.

Compositional data
  Data that carry relative information only, where the total is an artefact of the sequencing depth. A count table is compositional.

Rarefaction
  Subsampling each sample to the same depth, so that richness can be compared. It makes samples comparable and it discards reads.

PERMANOVA
  A permutation test on a distance matrix, for a difference between group centroids. It reports a pseudo-F, an R² and a p-value.

R²
  The share of the distance that the factor explains. With PERMANOVA it is an effect size, and it must travel with the p-value.

PERMDISP
  A permutation test for a difference in spread between groups. A significant PERMANOVA needs PERMDISP before you can say that the groups differ in position.

pseudo-F
  The ratio of between-group to within-group sums of squared distances in PERMANOVA.

Permutation p-value
  The share of permuted labels that reach the observed statistic, with the observed case counted. The smallest value with 999 permutations is 0.001, and the value is never 0.

PCoA
  Principal coordinates analysis. It places samples in a low-dimensional space from a distance matrix.

NMDS
  Non-metric multidimensional scaling. It preserves rank order, not distance, and it reports stress.

Batch effect
  A difference that comes from the preparation or the instrument and not from the factor of interest. The pipeline marks `qc_` and `run_` columns as diagnostics, and permutes within a recorded batch.

Rarefaction curve
  Observed richness against depth. It shows whether the depth captured the richness of the sample.

Good's coverage
  An estimate of the share of the community that the reads represent. A low value means that the depth was insufficient.

Network
  A graph of features joined by co-occurrence edges above a stated threshold.

Modularity (Q)
  The share of the edges that fall inside modules, against the share expected by chance. Below 0.3 the pipeline reports the graph as not modular and says so in the figure.

RMT
  Random matrix theory. The pipeline compares the correlation spectrum with the Marchenko-Pastur bulk to test for structure that noise cannot produce.

Variogram
  Semivariance against distance, for spatial data. The fitted nugget, sill and range describe how fast the similarity decays.

iCAMP
  A phylogenetic bin-based null model analysis that assigns the share of community turnover to selection, drift, dispersal and homogenising dispersal.

IndVal
  An indicator value for a taxon and a group: the product of its specificity to the group and its fidelity within it.
```
