"""Infer the sequencing platform, instrument class and chemistry from reads alone.

The archive labels a study with a platform, and the label is often wrong or absent. The
reads themselves carry evidence: length distribution, quality encoding, quality alphabet,
adapter remnants, homopolymer behaviour and the header format. This module reads a sample
of reads and turns that evidence into a ranked call with a stated reason per signal.

Nothing here is a classifier trained on a hidden corpus: every call is a rule with a
threshold, so a reviewer can check it. Conflicting evidence is reported rather than
averaged away, and a call is marked low confidence when the signals disagree. The header
is the strongest single signal when it is intact, but depositors rename headers, so a
header that disagrees with the read geometry is reported as a conflict, not as the answer.
"""

from __future__ import annotations

import gzip
import re
import statistics
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator

import dnaio

# Quality encodings. Phred+33 starts at '!'; Phred+64 at '@'. A file whose lowest quality
# character is below ';' (Phred 26 in +64, Phred 26 in +33) cannot be +64, because +64 would
# make it a negative score.
PHRED33_MIN = 33
PHRED64_MIN = 64
LOW_CHAR = ord(";")

# Adapter and primer remnants that survive trimming often enough to identify a kit.
ADAPTERS = {
    "nextera": "CTGTCTCTTATA",
    "truseq": "AGATCGGAAGAGC",
    "truseq_small_rna": "TGGAATTCTCGG",
    "illumina_universal": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
}

# Header shapes. Each pattern is anchored at the start of the read name.
HEADER_PATTERNS = (
    ("illumina_miseq", re.compile(r"^M\d{5}:\d+:\d{9}-[A-Z0-9]+:\d+:\d{4}:\d+:\d+")),
    ("illumina_hiseq", re.compile(r"^[DE]0\d{4}:\d+:[A-Z0-9]+:\d+:\d{4}:\d+:\d+")),
    ("illumina_nextseq", re.compile(r"^N[A-Z0-9]{5}:\d+:[A-Z0-9]+:\d+:\d{4}:\d+:\d+")),
    ("illumina_novaseq", re.compile(r"^A\d{5}:\d+:[A-Z0-9]+:\d+:\d{4}:\d+:\d+")),
    ("illumina_ga", re.compile(r"^HWUSI-EAS\d+")),
    ("ont", re.compile(r"(^[0-9a-f]{8}-[0-9a-f]{4}-|runid=|ch=\d+)")),
    ("pacbio", re.compile(r"(/ccs$|/1/ccs|movieName=|^m\d{6}_\d{6}_\d{6})")),
)

# 454 SFF to FASTA conversion appends "length=" to the header, and 454 amplicon pipelines
# keep a "_1" mate suffix on renamed reads.
HEADER_454 = re.compile(r"(length=\d+\s*$|_length=\d+\s*$)")
HEADER_454_MID = re.compile(r"^[A-Z0-9]{13,15}_\d+\s*$")


@dataclass
class FileProfile:
    """What one file says about the instrument that produced it."""

    path: str
    records: int = 0
    format: str = "unknown"
    encoding: str = "unknown"
    length_median: float = 0.0
    length_min: int = 0
    length_max: int = 0
    length_sd: float = 0.0
    length_mode_fraction: float = 0.0
    mean_quality: float | None = None
    low_quality_fraction: float | None = None
    distinct_quality_symbols: int | None = None
    gc_fraction: float = 0.0
    n_fraction: float = 0.0
    adapter: str | None = None
    header_kind: str | None = None
    header_examples: list[str] = field(default_factory=list)
    homopolymer_indel_rate: float | None = None


def _open(path: Path) -> Iterator:
    return dnaio.open(str(path))


def _length_spread(lengths: list[int]) -> tuple[float, float]:
    """Median and relative spread, the two numbers that separate fixed-length from long-read."""
    if not lengths:
        return 0.0, 0.0
    median = float(statistics.median(lengths))
    sd = float(statistics.pstdev(lengths)) if len(lengths) > 1 else 0.0
    return median, (sd / median if median else 0.0)


def _mode_fraction(lengths: list[int]) -> float:
    """The share of reads sitting on the most common length.

    Fixed-length Illumina amplicons put most reads on one or two lengths. A 454 or ONT run
    spreads across many, so this one number separates the geometries without a threshold on
    the platform name.
    """
    if not lengths:
        return 0.0
    counts = Counter(lengths)
    return counts.most_common(1)[0][1] / len(lengths)


def _homopolymer_indel_rate(sequences: list[str]) -> float | None:
    """A crude 454/Ion signal: excess homopolymer length variation against the consensus.

    For each read, the number of homopolymer runs whose length differs from the run length
    at the same position in the sample consensus, divided by the number of runs compared.
    Substitution-driven platforms leave this near zero; 454 and Ion Torrent do not. The
    consensus is a per-position majority over the sampled reads, which is adequate when
    most reads come from the same amplicon.
    """
    if len(sequences) < 5:
        return None
    width = min(len(s) for s in sequences[:200])
    if width < 50:
        return None
    columns = [Counter(s[i] for s in sequences[:200] if i < len(s)) for i in range(width)]
    consensus = "".join(col.most_common(1)[0][0] for col in columns)
    runs_consensus = _runs(consensus)
    if not runs_consensus:
        return None
    compared = 0
    differing = 0
    for sequence in sequences[:200]:
        runs = _runs(sequence[:width])
        if len(runs) != len(runs_consensus):
            continue
        for (base, length), (cbase, clength) in zip(runs, runs_consensus):
            if base != cbase:
                continue
            compared += 1
            if length != clength:
                differing += 1
    return (differing / compared) if compared else None


def _runs(sequence: str) -> list[tuple[str, int]]:
    """Homopolymer runs as (base, length) pairs."""
    runs: list[tuple[str, int]] = []
    for base in sequence:
        if runs and runs[-1][0] == base:
            runs[-1] = (base, runs[-1][1] + 1)
        else:
            runs.append((base, 1))
    return runs


def profile_file(path: str | Path, *, max_reads: int = 5000) -> FileProfile:
    """Read up to `max_reads` records and describe them."""
    file_path = Path(path)
    profile = FileProfile(path=str(file_path))
    lengths: list[int] = []
    qualities: list[int] = []
    symbols: Counter[str] = Counter()
    sequences: list[str] = []
    gc = 0
    ambiguous = 0
    bases = 0
    adapter_hits: Counter[str] = Counter()

    with _open(file_path) as handle:
        for record in handle:
            if len(lengths) >= max_reads:
                break
            sequence = record.sequence.upper()
            length = len(sequence)
            lengths.append(length)
            if len(sequences) < 200:
                sequences.append(sequence)
            bases += length
            gc += sequence.count("G") + sequence.count("C")
            ambiguous += sequence.count("N")
            header = record.name or ""
            if not profile.header_examples:
                profile.header_examples.append(header[:80])
            if profile.header_kind is None:
                profile.header_kind = _header_kind(header)
            quality = record.qualities
            if quality:
                profile.format = "fastq"
                qualities.extend(ord(char) for char in quality)
                symbols.update(quality)
            elif profile.format == "unknown":
                profile.format = "fasta"
            upper = sequence
            for name, motif in ADAPTERS.items():
                if motif in upper:
                    adapter_hits[name] += 1

    profile.records = len(lengths)
    if not lengths:
        return profile
    profile.length_median, _ = _length_spread(lengths)
    profile.length_min = min(lengths)
    profile.length_max = max(lengths)
    profile.length_sd = float(statistics.pstdev(lengths)) if len(lengths) > 1 else 0.0
    profile.length_mode_fraction = _mode_fraction(lengths)
    profile.gc_fraction = gc / bases if bases else 0.0
    profile.n_fraction = ambiguous / bases if bases else 0.0
    profile.adapter = adapter_hits.most_common(1)[0][0] if adapter_hits else None
    profile.homopolymer_indel_rate = _homopolymer_indel_rate(sequences)
    if qualities:
        minimum = min(qualities)
        # A file whose lowest quality character is '@' or above is ambiguous: modern Phred+33
        # data at Q31+ looks the same as Phred+64. Default to +33, which is what almost all
        # data since 2011 uses, and say the encoding is ambiguous rather than assert +64 on
        # the strength of a single threshold.
        if minimum < ord(";"):
            offset, profile.encoding = PHRED33_MIN, "phred+33"
        elif minimum >= ord("K"):
            offset, profile.encoding = PHRED64_MIN, "phred+64"
        else:
            offset, profile.encoding = PHRED33_MIN, "phred+33 (ambiguous: no low-quality bases)"
        scores = [value - offset for value in qualities]
        profile.mean_quality = sum(scores) / len(scores)
        profile.low_quality_fraction = sum(1 for score in scores if score < 20) / len(scores)
        profile.distinct_quality_symbols = len(symbols)
    return profile


def _header_kind(header: str) -> str:
    """Name the header convention, or 'renamed' when it looks deposited and edited."""
    for name, pattern in HEADER_PATTERNS:
        if pattern.search(header):
            return name
    # 454 output keeps the flowgram name as a second, colon-free token:
    # "ERR2010981.1 IXZV7ZW01EF4XJ/2". Illumina names are colon-delimited.
    fields = header.split()
    if len(fields) >= 2 and ":" not in header and re.fullmatch(r"[A-Z0-9]{8,16}/?[12]?", fields[1]):
        return "roche454"
    if HEADER_454.search(header) or HEADER_454_MID.search(header):
        return "roche454"
    if re.match(r"^[A-Z]{2,4}\d{6,}\.\d+", header):
        return "ncbi_accession"
    return "renamed"


@dataclass
class Call:
    """One ranked inference with its evidence."""

    name: str
    confidence: str
    reasons: list[str]

    def as_dict(self) -> dict:
        return {"call": self.name, "confidence": self.confidence, "reasons": self.reasons}


def _geometry(profile: FileProfile) -> list[Call]:
    """Platform family from read geometry alone, independent of any header."""
    calls: list[Call] = []
    median = profile.length_median
    spread = (profile.length_sd / median) if median else 0.0
    # A FASTA file has no quality string, so the quality families go quiet. That is a
    # limitation to record, not a platform candidate: letting "unknown" compete in the
    # merge made it win and hide a real geometry call.
    if median >= 1000 and spread >= 0.15:
        calls.append(Call("oxford_nanopore", "medium",
                          [f"median length {median:.0f} bp with spread {spread:.0%}"]))
    if median >= 800 and spread < 0.15:
        calls.append(Call("pacbio", "medium",
                          [f"long, low-variance reads: median {median:.0f} bp, spread {spread:.0%}"]))
    # Trimmed reads drift off the modal length, so a strict modal share missed ordinary
    # 150 bp Illumina files whose 3' ends had been quality-trimmed. Low spread is the
    # better test when the mode is diluted; high modal share still carries the strong case.
    if 70 <= median <= 350 and (profile.length_mode_fraction >= 0.5 or spread <= 0.12):
        calls.append(Call("illumina_short", "high" if profile.length_mode_fraction >= 0.5 else "medium",
                          [f"median {median:.0f} bp with spread {spread:.0%} and "
                           f"{profile.length_mode_fraction:.0%} on the modal length: "
                           "fixed-length short-read geometry"]))
    # 454 amplicons spread widely (one ERR2010981 file runs 56-672 bp), so a modal-share
    # floor suppressed the call. Spread is the reliable part of the geometry.
    if 250 <= median <= 700 and spread >= 0.10:
        calls.append(Call("long_amplicon", "medium",
                          [f"median {median:.0f} bp with spread {spread:.0%} and "
                           f"{profile.length_mode_fraction:.0%} on the modal length: "
                           "variable-length amplicon, typical of 454 or Ion Torrent"]))
    return calls


def _encoding_calls(profile: FileProfile) -> list[Call]:
    calls: list[Call] = []
    if profile.encoding == "phred+64":
        calls.append(Call("pre-2011 illumina_or_454", "medium",
                          ["Phred+64 encoding: Illumina 1.3-1.7 or Roche 454 era"]))
    if profile.distinct_quality_symbols is not None and profile.distinct_quality_symbols <= 8:
        calls.append(Call("two_colour_illumina", "low",
                          [f"only {profile.distinct_quality_symbols} distinct quality symbols: "
                           "consistent with two-colour chemistry (NextSeq, NovaSeq, MiniSeq)"]))
    return calls


def _header_calls(profile: FileProfile) -> list[Call]:
    kind = profile.header_kind
    if not kind or kind == "renamed":
        return [Call("header_unusable", "high",
                     ["read names do not follow an instrument convention, so the header "
                      "cannot be used to name the instrument"])]
    if kind == "roche454":
        return [Call("roche454", "medium",
                     ["header carries the 454 SFF 'length=' suffix or a MID-style prefix"])]
    if kind.startswith("illumina"):
        return [Call(kind, "high", [f"header matches the {kind} convention"])]
    if kind == "ont":
        return [Call("oxford_nanopore", "high", ["header carries an ONT run or channel field"])]
    if kind == "pacbio":
        return [Call("pacbio", "high", ["header carries a PacBio movie or CCS marker"])]
    return []


def _chemistry(profile: FileProfile) -> list[Call]:
    """Chemistry from the modal read length, which is set by the cycle count."""
    calls: list[Call] = []
    mode = int(round(profile.length_median))
    if profile.format != "fastq":
        return calls
    # Trimming shortens the modal length below the cycle count, so the call uses bands
    # rather than exact values. A 238 bp mode is a trimmed 250-cycle run, not an unknown.
    if 135 <= mode <= 165:
        calls.append(Call("2x150", "medium", [f"modal length {mode} bp: 150-cycle chemistry"]))
    elif 220 <= mode <= 265:
        calls.append(Call("2x250", "medium", [f"modal length {mode} bp: 250-cycle chemistry"]))
    elif 280 <= mode <= 310:
        calls.append(Call("2x300", "medium", [f"modal length {mode} bp: 300-cycle chemistry"]))
    if profile.mean_quality is not None and profile.mean_quality >= 35 and profile.low_quality_fraction is not None and profile.low_quality_fraction < 0.01:
        calls.append(Call("modern_chemistry", "low",
                          [f"mean Q{profile.mean_quality:.0f} with "
                           f"{profile.low_quality_fraction:.1%} below Q20"]))
    return calls


def summarise(profiles: Iterable[FileProfile]) -> dict:
    """Merge per-file evidence into one call per signal family, keeping conflicts visible."""
    profiles = list(profiles)
    if not profiles:
        return {"platform": {"call": "unknown", "confidence": "low", "reasons": ["no reads read"]}}
    first = profiles[0]
    geometry: list[Call] = []
    encoding: list[Call] = []
    headers: list[Call] = []
    chemistry: list[Call] = []
    for profile in profiles[:20]:
        geometry.extend(_geometry(profile))
        encoding.extend(_encoding_calls(profile))
        headers.extend(_header_calls(profile))
        chemistry.extend(_chemistry(profile))

    def merge(calls: list[Call], subject: str) -> dict:
        if not calls:
            return {"call": "unknown", "confidence": "low", "reasons": [f"no {subject} signal"]}
        names = Counter(call.name for call in calls)
        name, _ = names.most_common(1)[0]
        supporting = [call for call in calls if call.name == name]
        conflicts = sorted({call.name for call in calls if call.name != name})
        reasons: list[str] = []
        for call in supporting[:3]:
            reasons.extend(call.reasons)
        if conflicts:
            reasons.append("conflicting signals: " + ", ".join(conflicts))
        level = "high" if len(supporting) >= len(calls) * 0.7 and not conflicts else "medium"
        if conflicts and len(supporting) <= len(calls) * 0.5:
            level = "low"
        return {"call": name, "confidence": level, "reasons": reasons}

    platform_geometry = merge(geometry, "read-geometry")
    platform_header = merge(headers, "header")
    if platform_header["call"] == "header_unusable":
        platform_header = {"call": "unknown", "confidence": "low",
                           "reasons": platform_header["reasons"]}

    # A 454 header and a 300-600 bp spread describe the same instrument, so they agree.
    # Without this, the two families were compared by name and always looked contradictory.
    compatible = {("long_amplicon", "roche454"), ("roche454", "long_amplicon")}
    platform = platform_geometry
    if platform_header["call"] not in ("unknown",) and platform_geometry["call"] not in ("unknown",):
        if (platform_geometry["call"], platform_header["call"]) in compatible:
            platform = {"call": platform_header["call"], "confidence": "high",
                        "reasons": platform_geometry["reasons"] + platform_header["reasons"]}
        elif platform_header["call"] != platform_geometry["call"]:
            platform = {
                "call": platform_geometry["call"],
                "confidence": "low",
                "reasons": platform_geometry["reasons"]
                + [f"header suggests {platform_header['call']}, geometry suggests "
                   f"{platform_geometry['call']}: headers were probably renamed"],
            }
        else:
            platform = {"call": platform_geometry["call"], "confidence": "high",
                        "reasons": platform_geometry["reasons"] + platform_header["reasons"]}
    elif platform_geometry["call"] == "unknown" and platform_header["call"] != "unknown":
        platform = platform_header

    return {
        "platform": platform,
        "instrument": platform_header,
        "encoding": merge(encoding, "quality-encoding"),
        "chemistry": merge(chemistry, "read-length"),
        "files": [
            {
                "path": profile.path,
                "records": profile.records,
                "format": profile.format,
                "encoding": profile.encoding,
                "length_median": round(profile.length_median, 1),
                "length_min": profile.length_min,
                "length_max": profile.length_max,
                "length_sd": round(profile.length_sd, 1),
                "modal_fraction": round(profile.length_mode_fraction, 3),
                "mean_quality": None if profile.mean_quality is None else round(profile.mean_quality, 1),
                "distinct_quality_symbols": profile.distinct_quality_symbols,
                "gc_fraction": round(profile.gc_fraction, 4),
                "n_fraction": round(profile.n_fraction, 5),
                "adapter": profile.adapter,
                "header_kind": profile.header_kind,
                "header_example": profile.header_examples[0] if profile.header_examples else None,
                "homopolymer_indel_rate": None
                if profile.homopolymer_indel_rate is None
                else round(profile.homopolymer_indel_rate, 4),
            }
            for profile in profiles[:20]
        ],
        "sampled_files": len(profiles[:20]),
        "first_file": first.path,
    }
