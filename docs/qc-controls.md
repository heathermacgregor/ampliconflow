# QC controls

A control only tests what its ground truth actually contains. The mock community is 16S
and good quality, but its primers were already removed, so it cannot test primer
detection or trimming at all. Each operation below therefore gets a control whose ground
truth exercises that operation.

All controls are public archive data. Fixtures are 200-read subsamples stored in
`tests/fixtures/`; the fetch recipes reproduce them exactly.

## Verified controls (2026-09-10)

| operation under test | control | ground truth it carries | source | measured |
|---|---|---|---|---|
| 16S identity, library quality | `PRJDB14400` mock community, run `DRR409460` R1 | known-composition bacterial mock, good quality | DDBJ via ENA, `https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR409/DRR409460/DRR409460_1.fastq.gz` (first 25 MB fetched with an HTTP range request, first 2000 reads kept) | 16S via signature 92.0% (200 reads) and 97.0% (2000 reads); median 351 bp; Q30 71.9%; primers absent; adapters 0%; PhiX 0%; gate PASS |
| primer detection and trimming | LUCAS, run `SRR24061660` R1 (`lucas_full` on thar) | primers retained at the read ends | ENA accession, local copy at `projects/lucas_full` | primer state present; anchored 45.6% and 47.4%; exact 38.2% and 7.6%; median 238 bp, uniform; 16S signature 97.5% |
| adapter read-through, low quality, failing identity | CALeDNA, run `SRR13730750` R1 | Nextera transposase read-through plus poor base quality | ENA accession, local copy at `projects/PRJNA702201` | Nextera 51.85% (2000 reads); Q30 62.1%; signature 26.2%; primer state present; gate FAIL on 16S identity |
| primer trimming and trim validation | LUCAS, run `SRR24061660` R1 (same file as above) | primers present at the read ends, so trimming has something real to remove | local copy at `projects/lucas_full` | `ampflow trim` removes the anchored primer from 84 of 200 reads (the rest carry no anchored primer); anchored rate falls 49.5% to 49.5% overall with the trimmed reads cleared, mean length 238 to 230; validation PASSES as a strict improvement |

Fixtures: `mock_DRR409460_r1_200.fastq.gz`, `lucas_primers_SRR24061660_r1_200.fastq.gz`,
`caledna_adapters_SRR13730750_r1_200.fastq.gz`.

## Pending controls

| operation | control needed | plan |
|---|---|---|
| paired-end merging | mock `DRR409460` R1 and R2 as a pair | fetch a partial R2 with the same range recipe; assert merged length is about 350 bp and that the checks agree on merged and unmerged reads |
| PhiX contamination | a run with a documented PhiX spike | search ENA for a small run with a spike in its metadata; if none is small enough, synthesise a benchmark spike (replace 2% of reads with the PhiX sequence) and label it synthetic |
| chimera detection | a chimera-bearing library, or synthesised chimeras | synthesise chimeras from two mock references with a fixed seed, and label them synthetic |
| concatenated mates and odd orientation | no real file has been found yet | currently covered by synthesised reads in `tests/test_orientation.py` (forward plus reverse site with a long tail). The LUCAS project turned out to be already merged, so it is a primers-present control rather than a concatenated one |
| degraded base quality | not reproducible from archives | synthesise by rewriting quality strings to a fixed low Q; document the transformation |
| non-16S negative | an 18S or ITS amplicon library | `test_18s_v5` on thar had no accessible small file; `test_non16s` scored 75.8% on the 16S signature, so it is **not** a negative control and must not be used as one |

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
  and LUCAS controls are clean, CALeDNA warns at 51.9% read-through. PhiX has no positive
  control yet, so that threshold is uncalibrated.
