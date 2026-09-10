# QC controls

A control only tests what its ground truth actually contains. The mock community is 16S
and good quality, but its primers were already removed, so it cannot test primer
detection or trimming at all. Each operation below therefore gets a control whose ground
truth exercises that operation.

Most controls are public archive data. Fixtures are 200-read subsamples stored in
`tests/fixtures/`; the fetch recipes reproduce them exactly. Where no small public
positive control exists, a synthetic control is built from a public file and labelled
synthetic: its ground truth is constructed, not observed.

## Verified controls (2026-09-10)

| operation under test | control | ground truth it carries | source | measured |
|---|---|---|---|---|
| 16S identity, library quality | `PRJDB14400` mock community, run `DRR409460` R1 | known-composition bacterial mock, good quality | DDBJ via ENA, `https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR409/DRR409460/DRR409460_1.fastq.gz` (first 25 MB fetched with an HTTP range request, first 2000 reads kept) | 16S via signature 92.0% (200 reads) and 97.0% (2000 reads); median 351 bp; Q30 71.9%; primers absent; adapters 0%; PhiX 0%; gate PASS |
| primer detection and trimming | LUCAS, run `SRR24061660` R1 (`lucas_full` on thar) | primers retained at the read ends | ENA accession, local copy at `projects/lucas_full` | primer state present; anchored 45.6% and 47.4%; exact 38.2% and 7.6%; median 238 bp, uniform; 16S signature 97.5% |
| adapter read-through, low quality, failing identity | CALeDNA, run `SRR13730750` R1 | Nextera transposase read-through plus poor base quality | ENA accession, local copy at `projects/PRJNA702201` | Nextera 51.85% (2000 reads); Q30 62.1%; signature 26.2%; primer state present; gate FAIL on 16S identity |
| primer trimming and trim validation | LUCAS, run `SRR24061660` R1 (same file as above) | primers present at the read ends, so trimming has something real to remove | local copy at `projects/lucas_full` | `ampflow trim` removes the anchored primer from 84 of 200 reads (the rest carry no anchored primer); anchored rate falls 49.5% to 49.5% overall with the trimmed reads cleared, mean length 238 to 230; validation PASSES as a strict improvement |
| PhiX contamination (**synthetic**) | mock `DRR409460` R1 with 2% of reads replaced by PhiX174 reads | a known contamination fraction, above the 1% fail threshold | built by `tools/make_controls.py` from the mock fixture and phiX174 `NC_001422.1` (genome cached at `tests/fixtures/phix174_NC_001422.fasta`); 4 of 200 reads replaced, seed 20260910 | PhiX 2.0%; 16S unchanged (signature 90.5%); gate FAILS on the PhiX check only |
| degraded base quality (**synthetic**) | mock `DRR409460` R1 with quality strings rewritten to a low ramp | uniformly poor base quality, the failure the `q30_warn` threshold guards | built by `tools/make_controls.py`: first 70% of each read set to Q20, the last 30% tapering to Q10 | Q30 0.0%, mean Q 18.5 (down from 71.9% / 31.6); 16S unchanged; gate WARNS on base quality and still PASSES |
| non-16S negative | 18S amplicon run `DRR014055` R1 | a real non-16S amplicon library | ENA, `https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR014/DRR014055/DRR014055.fastq.gz` (first 6 MB fetched with an HTTP range request, first 200 reads kept) | 16S signature 42.5% (below the 50% floor); identity `not_16S`; median 482 bp; Q30 80.1%; gate FAILS on 16S identity |
| orientation and mate classification | 16S V3-V4 pair, runs `DRR751721` R1 and R2 | a real paired library with primers present, so a mate can be told from a concatenated read | ENA, `https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR751/DRR751721/DRR751721_{1,2}.fastq.gz` (first 4 MB fetched with an HTTP range request, first 200 reads kept) | R1 dominant forward, merge advice "merge as paired-end"; R2 dominant both-ends; `concatenated_rate` 0.0 for both; primers present, anchored 98.5% (R1) and 91.5% (R2) |
| paired-end merging | 16S V3-V4 pair, runs `DRR751721` R1 and R2 (same files as above) | a real pair that overlaps to the amplicon | ENA | `ampflow merge` merges 166 of 200 pairs (83%); median merged length 461.5 bp (V3-V4 expected 400 to 500); mean overlap 142.8 bp; merged reads keep their primers (anchored 98.8%), still read as 16S, and the checker says "do not merge again" |

Fixtures: `mock_DRR409460_r1_200.fastq.gz`, `lucas_primers_SRR24061660_r1_200.fastq.gz`,
`caledna_adapters_SRR13730750_r1_200.fastq.gz`, `non16s_18s_DRR014055_200.fastq.gz`,
`pair_16s_DRR751721_r1_200.fastq.gz`, `pair_16s_DRR751721_r2_200.fastq.gz`,
`mock_DRR409460_r1_200_phix2.fastq.gz` (synthetic),
`mock_DRR409460_r1_200_lowq.fastq.gz` (synthetic).
Synthetic fixtures are rebuilt by `tools/make_controls.py`; the archive fixtures are
rebuilt by the range-request recipes recorded above.

## Pending controls

| operation | control needed | plan |
|---|---|---|
| chimera detection | a chimera-bearing library, or synthesised chimeras | the detector is not built yet; it is a separate feature. Synthesise chimeras from two mock references with a fixed seed once it exists, and label them synthetic |
| concatenated mates and odd orientation | no real file has been found yet | currently covered by synthesised reads in `tests/test_orientation.py` (forward plus reverse site with a long tail). The LUCAS project turned out to be already merged, so it is a primers-present control rather than a concatenated one |

## Open calibration issues

- **Poly-G heuristic versus metadata.** The mock control `DRR409460` is listed as
  Illumina MiSeq in the archive metadata, yet 95% of its 200-read sample carries a G-run
  in its last ten bases, which the fingerprint heuristic reads as two-channel chemistry
  (NextSeq, NovaSeq, MiniSeq). Either the metadata is wrong or the heuristic over-triggers
  on this library. Until a control exists with original Illumina headers and known
  chemistry, chemistry hints stay at medium confidence and are never used for gating.
- **Quality threshold.** `q30_warn` lowered from 0.80 to 0.70 on 2026-09-10: the mock
  control scores 71.9% (200 reads) and 77.5% (2000 reads), so 0.80 warned on a known-good
  run, while the CALeDNA control scores 60.0% to 62.1%, so 0.70 still separates them.
- **Identity threshold.** `min_16s_rate` 0.50 kept: mock 92% to 97%, CALeDNA 26%.
- **Contamination thresholds.** `adapter_warn` 0.05 and `phix_fail` 0.01 kept. The mock
  and LUCAS controls are clean, CALeDNA warns at 51.9% read-through. The synthetic PhiX
  spike (2%) fails the 1% threshold, so the threshold now separates a known spike from a
  clean library; the exact detection floor of the 50-mer match is still unmeasured.
- **Orientation no longer counts conserved-region hits as junctions.** The mate-pair
  control (`DRR751721`) exposed the concatenated-mate rule firing on 86% to 100% of normal
  reads: conserved-region primers (518R, 531R, 534R and friends) match the middle of every
  V3-V4 read, and the rule read that internal reverse site as a junction. `orientation`
  now builds the set of primers the library is seen to use as a reverse primer at a read
  end (`ANCHORED_SHARE` 0.70 of the reads) and counts an internal reverse site as a
  junction only when it names one of them. The real pair now scores 0.0 on a clean file.
  Residual limit: a genuinely mixed library, or one whose second primer anchors in under
  70% of reads, is not flagged (false negatives are preferred to false positives here).
  `concatenated_rate` stays a hint, never a gate.
