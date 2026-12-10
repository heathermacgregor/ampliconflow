# The pipeline, command by command

Each stage is a command. You can run each command on its own.

If a step fails, run that step again with the same arguments. The pipeline skips the stages that already finished.

```{figure} _static/pipeline.svg
:alt: Eight stages from study discovery to deployment, each with the command that runs it
:width: 100%

The command for each stage, in the order a study moves through them.
```

## What each command does

### 1. `ampflow find`

The command searches ENA or SRA. It prints candidate studies and their sample counts. It reads the archive. It writes nothing into a run directory.

Use this command to choose a study. Do not use it to process a study.

### 2. `ampflow run`

The command does the work: discover, QC, gate, trim, merge, feature table, taxonomy.

The command accepts a study accession with `--source ena`. It also accepts local reads as a directory, or a sheet with `--samplesheet`.

If a study fails the gate, the report gives the rule that excluded it. This is not a command failure.

```{dropdown} Design decision: the QC gate
The gate decides whether a run is fit to process. Where the data allow it, the gate decides for each sample in a study, not for the whole study.

The thresholds are settings. Each run records the values that it used.

| Rule | Threshold | Reason |
| --- | --- | --- |
| `min_reads` | 100 | Below this number there is not enough data to judge the primers or to build features. |
| `min_marker_rate` | 0.5 | At least half of the sampled reads must look like the declared marker. |
| `phix_fail` | 0.01 | More than 1% PhiX shows a spike-in mix, not a sample. |
| `adapter_warn` | 0.05 | Adapter read-through above 5% is a warning. At release it still blocks. |
| `q30_warn` | 0.70 | Below 70% Q30 the quality is too low for the feature stages. |
| `n_rate_warn` | 0.01 | More than 1% ambiguous bases shows a demultiplex or chemistry problem. |

#### Fail a study or exclude a sample

The gate excludes a sample when two conditions are true:

- the region call for the sample is confident;
- the reads of the sample contradict that call.

The gate does not fail the study because of a cohort label.

A review gives the reason. A cohort label was an artifact in 13 of 40 audited studies. A study-level block on that label kept 71 studies out for a reason that did not hold at sample level.

Adapter read-through is different. It is a correctness signal, not a length guess. At release it still blocks.

#### Why the thresholds are settings

You cannot argue with a hard-coded threshold. Each marker region also has a different tolerance.

As a setting, each threshold has three properties:

- `ampflow config show` prints the value that was used;
- the provenance entry names the value;
- a change for one study stays visible in that study's record.

A changed threshold does not become the new normal in silence.
```

````{dropdown} Design decision: DADA2 or vsearch
Two engines can build the feature table. You cannot use one in place of the other. The run records which engine produced the table.

#### DADA2

```bash
--engine dada2 --dada2-rscript /path/to/Rscript
```

DADA2 models the sequencing error from the quality scores. It resolves exact amplicon sequence variants. It is the correct engine for Illumina amplicon data with a quality string for each base.

DADA2 needs these inputs:

- FASTQ, with a quality string on each record;
- reads of a length that the error model can use;
- abundance information.

If the input is FASTA, DADA2 cannot model the error. There is no quality to model.

The pipeline must refuse this input. It must not make up qualities. A flat Q40 string makes the error model meaningless and the counts false. The release would then say that DADA2 produced those counts.

#### vsearch

```bash
--engine vsearch
```

The vsearch path maps reads to a reference with `usearch_global`. It keeps the reads that align at the set identity.

vsearch has no error model. It has no equivalent of the DADA2 quality filter. Its output is OTUs at an identity threshold, not ASVs. The documentation must say this.

vsearch accepts reads without quality strings. That is why it works on deposited FASTA. The same tolerance is its limit. On a dataset with real qualities, DADA2 is the better choice. The engine is recorded, so the reader can see which engine ran.

#### 454 and other non-Illumina amplicons

DADA2 was designed for Illumina error, which is mostly substitutions.

Roche 454 and Ion Torrent make errors in homopolymer length. DADA2 does not model these errors. 454 data from that period often arrives as FASTA with no qualities.

For such data, there are two defensible options:

- the OTU table from the authors;
- a denoiser made for 454.

DADA2 with invented qualities is not an option.

The `ampflow platform` stage helps here. It flags a study that is labelled Illumina but has reads of 300 to 600 bp with a wide spread and 454 headers. The flag comes before the engine choice.

#### Why both engines remain

The archive contains mixed data.

If the pipeline removed the vsearch path, every deposit without qualities would be impossible to process. If it removed DADA2, the studies that support exact variants would lose that table.

The engine is a recorded parameter. It is not a hidden global setting.
````

```{dropdown} Design decision: infer the platform from the reads
The platform field in the archive is often missing or wrong. Platform inference reads the files themselves. It reports a call with a confidence value and the reasons.

#### Signals

| Signal | What it shows |
| --- | --- |
| Length median and length spread | long-read data (ONT, PacBio) against fixed-length short-read data against variable amplicon data |
| Modal fraction | fixed-length chemistry against a spread of lengths |
| Quality encoding | Phred+33 modern data against Phred+64 data (Illumina 1.3 to 1.7, 454 era) |
| Distinct quality symbols | two-colour chemistry (NextSeq, NovaSeq, MiniSeq) against four-colour chemistry |
| Adapter remnants | Nextera libraries against TruSeq libraries |
| Homopolymer indel rate | 454 and Ion Torrent against platforms with mostly substitution errors |
| Header convention | the instrument family, when the header was not renamed |

#### Why rules, not a trained classifier

A trained classifier needs a labelled corpus of the exact data types that it will meet. The archive does not provide such a corpus.

A rule has a stated threshold. A reviewer can check the rule against one file. If the rule is wrong, the output shows the reason.

A classifier returns "NovaSeq, 0.87". You cannot argue with that answer.

#### Confidence and conflict

Each family of signals gives its own call. If the calls agree, the confidence is high.

If the header says one instrument and the read geometry says another, the output reports the conflict and lowers the confidence. It does not average the two.

Renamed headers are common. A 454-style flowgram name on a fixed-length 150 bp file shows a rename. It does not show 454 chemistry.

A FASTA file has no quality string. The quality signal families then give no call. The output records this as a limitation. It does not count the missing signal as a vote.

#### Known weakness

The two-colour call from the number of quality symbols is a heuristic with low confidence. The output reports it with low confidence for that reason. It never names an instrument alone.

#### What the stage does not do

The stage does not change the engine choice of the pipeline. It reports. The engine stays a recorded parameter of the run.

Automatic engine selection needs evidence that the inference is more often correct than the archive label. The project has not run that comparison.
```

```{dropdown} Design decision: one truncation length per table
DADA2 compares exact sequences across samples, so the runs in one table must be truncated at the same base. When the runs agree within 20 percent of their median length, the pipeline takes the shortest length they ask for. When they disagree by more, it truncates nothing and lets truncQ and maxEE filter each read's own tail, because a shared minimum would then cut the table far below what most runs can support.

The decision, the per-run lengths, the median, the spread and the alternatives that lost are recorded in the manifest under `processing.truncation`.
```

### 3. `ampflow status`

The command prints the contents of the run directory, from the manifest. Run this command before you trust a table.

### 4. `ampflow tree`

The command aligns `cluster/features.fa` with `mafft --auto`. It builds the tree with `FastTree -nt`. It writes `tree/features.aligned.fa` and `tree/tree.nwk`.

````{dropdown} Design decision: a tree is an annex
A tree is an annex to a run. It is not a condition for the run.

The table and the counts are complete without a tree. For that reason, a missing aligner or a failed tree does not fail a study.

#### Method

`mafft --auto` aligns the feature FASTA. Then `FastTree -nt -quiet` builds a nucleotide tree.

The run records these items in `processing.tree` in its manifest:

- the method string;
- the alignment path;
- the tree path;
- the tool versions.

The stage reads the versions from the tools.

#### Why these tools

`mafft --auto` selects an alignment strategy from the input size. One command thus serves a study with 30 features and a study with 5,000 features. You do not set a flag for each study.

`FastTree` is fast enough to build one tree per study on a shared cluster. That is the unit here: one tree for each study, and hundreds of studies. It is not one tree for the whole dataset.

The cost is accuracy. A slower program with maximum likelihood would give a better-supported tree. The manifest records the method string, so the reader sees which method ran. The reader does not have to assume the strongest method.

#### Why the stage checks the product, not only the exit code

MAFFT can exit with code zero and write no file. A killed task can also leave a zero-byte file.

The stage therefore needs a non-empty product before it reports success. If the writer compressed the product by suffix, the stage accepts a compressed product.

Without this check, an empty alignment went to FastTree. The error then blamed FastTree for a problem that started upstream.

#### Add a tree to a finished run

```bash
ampflow tree /path/to/runs/STUDY
ampflow publish /path/to/runs/STUDY --out /path/to/releases/STUDY-YYYYMMDD
```

`tree` builds the alignment and the tree again from `cluster/features.fa`. It does not repeat the denoise or the taxonomy. The next publish carries the tree into the release.
````

### 5. `ampflow analyze`

The command runs the downstream statistics on the table. The chain is:

1. a prevalence filter;
2. closure;
3. CLR or Hellinger;
4. PCoA, PERMANOVA and PERMDISP.

The record gives each transform, its parameters and the step that used it.

On a release, use `ampflow analyse` instead. It runs every analysis that the release supports, writes the report and the SVG panels, and runs the post-release QC first. The [analysis guide](analysis.md) gives the details.

### 6. `ampflow publish`

The command writes the release. The release contains:

- the count table, the representative sequences and the taxonomy;
- the samples, the runs and the tree;
- the QC, `provenance.jsonl`, `manifest.json` and `checksums.txt`;
- the RO-Crate metadata.

### 7. `ampflow validate-release`

The command checks the release against the web contract. It checks two things:

- each file in the manifest exists, with the recorded size and hash;
- all required files are present.

This command finds a release that looks correct until a consumer reads it.

### 8. Hosting

Hosting is yours, and it is optional. A release is a directory that contains its own data: tables, sequences, taxonomy, metadata, tree, QC, provenance, manifest and checksums.

You can copy the release to any host, or read it from disk. Steps 1 to 7 do not assume a web server. The pipeline writes only to the paths that you give it.

This step is in the figure as a reminder. Publishing data is a separate act. It is not a required command.

## Resume a run

The pipeline skips a stage when its products exist. Use `--force` to run the stage again.

A run that stopped at the feature table resumes at the feature table. It does not download the reads again. `ampflow tree` on a finished run costs one alignment. It does not denoise again.

## The record

Each stage appends one line to `provenance.jsonl` in the run directory. The line gives:

- the tool and its version;
- the parameters;
- the input and output hashes;
- the command line;
- the host and the timestamps.

`ampflow publish` copies this file into the release and names it in `manifest.json`. The record travels with the data.
