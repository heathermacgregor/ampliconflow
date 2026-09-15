"""Instrument and platform inference from FASTQ headers.

What headers can tell us, most reliable first:

1. The header style identifies the platform family with high confidence:
   - Illumina coordinate style: `@A00488:123:HGVJYDSXY:1:1101:1000:1000 1:N:0:ACGTACGT`
     carries instrument ID, run, flowcell, lane, tile, x, y and mate.
   - SRA/ENA-rewritten Illumina: `@SRR13730750.1 1/1`. The instrument ID is gone.
   - MGI/BGI DNBSEQ: `@V300012345L1C001R0010000001/1`.
   - Oxford Nanopore: `@<uuid> runid=<id> read=.. ch=..`.
   - PacBio: `@m64011_190830_220126/1/ccs`, where `m64011` is the instrument.
   - Legacy 454: a 14-character run token followed by `_` and a read number.
2. From an Illumina instrument prefix, an empirical model hint. This mapping is not
   specified by any vendor document and is reported as a hint, never as a fact.
3. Read length and quality profile give a weak corroborating hint only.

What it cannot do: recover an instrument from SRA/ENA-rewritten headers. That is the
common case for archived data, and it is why the reliable source for instrument remains
the archive metadata (ENA/SRA `instrument_platform` and `instrument_model`). Header
inference is therefore a cross-check, and a mismatch between metadata and headers is
worth flagging.

Origin: new. The legacy tree trusted metadata only and never looked at headers.
"""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

DEFAULT_MAX_READS = 1_000

ILLUMINA_COORDS = re.compile(
    r"^@(?P<instrument>[A-Za-z0-9]+):(?P<run>\d+):(?P<flowcell>[A-Za-z0-9-]+):"
    r"(?P<lane>\d+):(?P<tile>\d+):(?P<x>\d+):(?P<y>\d+)(?:\s+(?P<comment>.*))?$"
)
SRA_REWRITTEN = re.compile(r"^@(?P<accession>[A-Z]{3}\d+)\.(?P<index>\d+)(?:\s+(?P<mate>\d)/\d)?$")
MGI_DNBSEQ = re.compile(r"^@(?P<instrument>[A-Z0-9]{8,}?)L\d+C\d+R\d+")
PACBIO = re.compile(r"^@m(?P<instrument>\d{5})_\d{6}_\d{6}")
ONT = re.compile(r"runid=(?P<run>[0-9a-fA-F-]{8,})")
LEGACY_454 = re.compile(r"^@(?P<run>[A-Z0-9]{13,14})_\d{4}")

# Empirical instrument-prefix hints. Not vendor-specified; treat as a hint.
INSTRUMENT_HINTS: tuple[tuple[str, str], ...] = (
    ("MN", "MiniSeq"),
    ("M0", "MiSeq"),
    ("A0", "NovaSeq 6000"),
    ("D0", "NextSeq 500/550"),
    ("VH", "NextSeq 1000/2000"),
    ("NB", "NextSeq 1000/2000"),
    ("K0", "HiSeq 3000/4000"),
    ("H", "HiSeq 2500 family"),
    ("C", "HiSeq 2000/2500"),
)

STYLE_PLATFORM: dict[str, str | None] = {
    "illumina": "illumina",
    "mgi": "mgi",
    "ont": "oxford-nanopore",
    "pacbio": "pacbio",
    "454": "454",
    "sra_rewritten": None,
    "unknown": None,
}


@dataclass(frozen=True)
class HeaderStyle:
    """What one read header says."""

    style: str
    instrument_id: str | None = None
    run_id: str | None = None
    flowcell: str | None = None
    mate: int | None = None


def classify_header(header: str) -> HeaderStyle:
    """Classify a single header line."""
    line = header.strip()
    if not line.startswith("@"):
        line = "@" + line
    if (match := ONT.search(line)) is not None:
        return HeaderStyle("ont", run_id=match.group("run"))
    if (match := PACBIO.match(line)) is not None:
        return HeaderStyle("pacbio", instrument_id=f"m{match.group('instrument')}")
    if (match := ILLUMINA_COORDS.match(line)) is not None:
        mate = None
        comment = match.group("comment") or ""
        if comment[:1].isdigit():
            mate = int(comment[0])
        return HeaderStyle(
            "illumina",
            instrument_id=match.group("instrument"),
            run_id=match.group("run"),
            flowcell=match.group("flowcell"),
            mate=mate,
        )
    if (match := MGI_DNBSEQ.match(line)) is not None:
        return HeaderStyle("mgi", instrument_id=match.group("instrument"))
    if (match := SRA_REWRITTEN.match(line)) is not None:
        mate = int(match.group("mate")) if match.group("mate") else None
        return HeaderStyle("sra_rewritten", mate=mate)
    if (match := LEGACY_454.match(line)) is not None:
        return HeaderStyle("454", run_id=match.group("run"))
    return HeaderStyle("unknown")


def model_hint(instrument_id: str | None) -> str | None:
    """Empirical model hint from an Illumina instrument ID prefix."""
    if not instrument_id:
        return None
    upper = instrument_id.upper()
    for prefix, model in INSTRUMENT_HINTS:
        if upper.startswith(prefix):
            return model
    return None


@dataclass(frozen=True)
class InstrumentReport:
    """Per-file instrument and platform inference."""

    path: str
    reads_examined: int
    styles: dict[str, int]
    platform: str | None
    instrument_id: str | None
    run_id: str | None
    model_hint: str | None
    confidence: str
    evidence: tuple[str, ...]

    @property
    def summary(self) -> str:
        if self.platform is None:
            return "unknown"
        if self.instrument_id and self.model_hint:
            return f"{self.platform} ({self.instrument_id}, likely {self.model_hint})"
        if self.instrument_id:
            return f"{self.platform} ({self.instrument_id})"
        return self.platform


def _headers(path: str | Path, max_reads: int) -> list[str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    headers: list[str] = []
    with opener(str(path), "rt") as handle:
        while len(headers) < max_reads:
            line = handle.readline()
            if not line:
                break
            if not line.startswith("@"):  # resynchronise on malformed input
                continue
            headers.append(line)
            for _ in range(3):  # skip sequence, plus, quality
                handle.readline()
    return headers


def infer_instrument(path: str | Path, *, max_reads: int = DEFAULT_MAX_READS) -> InstrumentReport:
    """Infer platform and instrument from the read headers of a FASTQ file."""
    headers = _headers(path, max_reads)
    styles: dict[str, int] = {}
    first_by_style: dict[str, HeaderStyle] = {}
    for header in headers:
        style = classify_header(header)
        styles[style.style] = styles.get(style.style, 0) + 1
        first_by_style.setdefault(style.style, style)

    total = len(headers)
    dominant = max(styles.items(), key=lambda item: item[1])[0] if styles else "unknown"
    platform = STYLE_PLATFORM.get(dominant)
    evidence: list[str] = [f"{total} headers read; styles: {styles}"]

    if dominant == "sra_rewritten":
        evidence.append(
            "headers were rewritten by SRA/ENA, so the instrument ID is not recoverable "
            "from the file; use archive metadata (instrument_platform, instrument_model)"
        )
        return InstrumentReport(
            path=str(path),
            reads_examined=total,
            styles=styles,
            platform=None,
            instrument_id=None,
            run_id=None,
            model_hint=None,
            confidence="none",
            evidence=tuple(evidence),
        )

    dominant_style = first_by_style.get(dominant)
    instrument_id = dominant_style.instrument_id if dominant_style else None
    hint = model_hint(instrument_id) if dominant == "illumina" else None
    if dominant == "illumina":
        evidence.append(
            "Illumina coordinate headers"
            + (f" with instrument {instrument_id}" if instrument_id else "")
            + (f" (prefix suggests {hint}; empirical hint, not vendor-specified)" if hint else "")
        )
        confidence = "high" if total and styles[dominant] / total >= 0.9 else "medium"
    elif dominant in ("ont", "pacbio"):
        confidence = "high" if total and styles[dominant] / total >= 0.9 else "medium"
        evidence.append(f"{dominant} read identifiers")
    elif platform is not None:
        confidence = "medium"
        evidence.append(f"{dominant} header style")
    else:
        confidence = "none"
        evidence.append("header style not recognised")

    return InstrumentReport(
        path=str(path),
        reads_examined=total,
        styles=styles,
        platform=platform,
        instrument_id=instrument_id,
        run_id=dominant_style.run_id if dominant_style else None,
        model_hint=hint,
        confidence=confidence,
        evidence=tuple(evidence),
    )


# -- verification: metadata vs headers vs chemistry -------------------------------

PLATFORM_ALIASES: dict[str, str] = {
    "illumina": "illumina",
    "mgi": "mgi",
    "bgi": "mgi",
    "dnbseq": "mgi",
    "oxford-nanopore": "oxford-nanopore",
    "nanopore": "oxford-nanopore",
    "ont": "oxford-nanopore",
    "pacbio": "pacbio",
    "454": "454",
    "ls454": "454",
}

# Instrument families by SBS channel count and read length. Empirical, a hint.
TWO_CHANNEL = ("nextseq", "novaseq", "miniseq")
FOUR_CHANNEL = ("miseq", "hiseq", "genome analyzer", "iseq")
LONG_READ = ("nanopore", "pacbio", "minion", "gridion", "promethion", "sequel", "revio")


def _norm_platform(value: str | None) -> str | None:
    if not value:
        return None
    text = value.strip().lower()
    return PLATFORM_ALIASES.get(text, text)


def chemistry_family(model: str | None) -> str | None:
    if not model:
        return None
    text = model.lower()
    if any(name in text for name in LONG_READ):
        return "long-read"
    if any(name in text for name in TWO_CHANNEL):
        return "two-channel"
    if any(name in text for name in FOUR_CHANNEL):
        return "four-channel"
    return None


def _family_of_chemistry(chemistry: str | None) -> str | None:
    if not chemistry:
        return None
    text = chemistry.lower()
    if "long-read" in text:
        return "long-read"
    if "two-channel" in text:
        return "two-channel"
    if "fixed-length" in text or "short-read" in text:
        return "four-channel"
    return None


def verify_instrument(
    *,
    header: InstrumentReport,
    chemistry: str | None = None,
    platform_metadata: str | None = None,
    model_metadata: str | None = None,
) -> dict[str, Any]:
    """Cross-check archive metadata, header inference and the chemistry fingerprint.

    Archive metadata is the reliable source; the header and the chemistry are corroboration.
    A platform mismatch is a failure, a model or chemistry mismatch is a warning, and a check
    with nothing to compare is `skipped` (an SRA-rewritten header carries no instrument id, so
    that is the common case). Nothing here is a substitute for the archive value.
    """
    checks: list[dict[str, str]] = []

    def add(name: str, status: str, detail: str) -> None:
        checks.append({"check": name, "status": status, "detail": detail})

    meta_platform = _norm_platform(platform_metadata)
    head_platform = _norm_platform(header.platform)
    if meta_platform and head_platform:
        if meta_platform == head_platform:
            add("platform_vs_headers", "pass", f"{head_platform} from both metadata and headers")
        else:
            add(
                "platform_vs_headers",
                "fail",
                f"metadata {meta_platform} vs headers {head_platform}",
            )
    else:
        add(
            "platform_vs_headers",
            "skipped",
            f"metadata={meta_platform or 'none'}, headers={head_platform or 'none'}",
        )

    model_metadata_clean = (model_metadata or "").strip()
    hint = header.model_hint
    if model_metadata_clean and hint:
        if (
            model_metadata_clean.lower() in hint.lower()
            or hint.lower() in model_metadata_clean.lower()
        ):
            add("model_vs_header_hint", "pass", f"{model_metadata_clean} matches hint {hint}")
        else:
            add(
                "model_vs_header_hint",
                "warn",
                f"metadata {model_metadata_clean} vs header hint {hint} (hint is empirical)",
            )
    else:
        add(
            "model_vs_header_hint",
            "skipped",
            f"metadata={model_metadata_clean or 'none'}, header hint={hint or 'none'}",
        )

    model_family = chemistry_family(model_metadata_clean or hint)
    chem_family = _family_of_chemistry(chemistry)
    if model_family and chem_family:
        if model_family == chem_family:
            add("chemistry_vs_model", "pass", f"{chem_family} from both model and reads")
        else:
            add(
                "chemistry_vs_model",
                "warn",
                f"model family {model_family} vs reads {chem_family}",
            )
    else:
        add(
            "chemistry_vs_model",
            "skipped",
            f"model family={model_family or 'none'}, chemistry={chem_family or 'none'}",
        )

    if any(check["status"] == "fail" for check in checks):
        status = "fail"
    elif any(check["status"] == "warn" for check in checks):
        status = "warn"
    else:
        status = "pass"
    return {"status": status, "checks": checks}
