# Inferring the instrument from reads

The archive's platform field is often missing or wrong. Platform inference reads the files
themselves and reports a call with a confidence and the reasons behind it.

## Signals

| Signal | What it separates |
| --- | --- |
| Length median and spread | long-read (ONT, PacBio) from fixed-length short-read from variable amplicon |
| Modal fraction | fixed-length chemistry from a spread of lengths |
| Quality encoding | Phred+33 modern data from Phred+64 (Illumina 1.3-1.7, 454 era) |
| Distinct quality symbols | two-colour chemistry (NextSeq, NovaSeq, MiniSeq) from four-colour |
| Adapter remnants | Nextera from TruSeq libraries |
| Homopolymer indel rate | 454 and Ion Torrent from substitution-dominated platforms |
| Header convention | instrument family, when the header was not renamed |

## Why rules rather than a trained classifier

A trained classifier needs a labelled corpus of the exact data types it will meet, and the
archive does not provide one. A rule with a stated threshold can be checked by a reviewer
against a single file, and when it is wrong the reason it was wrong is visible in the
output. A classifier that returns "NovaSeq, 0.87" cannot be argued with.

## Confidence and conflict

Each family of signals produces its own call. When they agree the result is high
confidence. When the header says one instrument and the geometry says another, the output
reports the conflict and lowers the confidence rather than averaging the two. Renamed
headers are common: a 454-style flowgram name on a fixed-length 150 bp file is evidence of
a rename, not of 454 chemistry.

A FASTA file has no quality string, so the quality families go quiet. That is recorded as a
limitation, not treated as a vote.

## Known weakness

The two-colour call from quality-symbol count is a heuristic with low confidence. It is
reported as low for that reason, and it is never used alone to name an instrument.

## What the stage does not do

It does not change the pipeline's engine choice by itself. It reports; the engine remains a
recorded parameter of the run. Automatic engine selection would need evidence that the
inference is right more often than the archive's own label, and that comparison has not been
run.
