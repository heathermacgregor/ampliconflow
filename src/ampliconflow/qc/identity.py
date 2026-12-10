"""Primer-independent 16S evidence: the conserved-motif signature.

Why this exists: the primer checker reports `primer_state = trimmed` on real libraries,
and on those reads anchored primer evidence is absent, so a primer-only 16S call says
"no" for data that is plainly 16S. This module supplies a second, independent signal.

Methods, with the accuracy and cost tradeoff made explicit:

- `primer`: anchored primer sites (`qc.primers`). Milliseconds, offline. Most specific
  when reads still carry primers at their ends.
- `signature`: count distinct conserved 16S motifs found anywhere in the read.
  Milliseconds, offline, no reference file. Weaker than alignment, far stronger than
  chance, because an exact (or one-mismatch) 16 to 20 nt conserved sequence occurring
  at random is vanishingly unlikely. This is the default for trimmed libraries.
- `alignment`: the accuracy tier. A vsearch `--usearch_global` of the reads against a
  reference UDB (`--identity-ref`), scored by the share of reads that align at or above a
  minimum identity. Seconds to minutes per file, and it needs a reference on disk.
  Position-agnostic, so a **full-length** 16S reference detects a read anywhere in the
  gene, which is why it is the right reference for this check.

`auto` (the default) uses primer evidence when the anchored primer rate meets the
threshold, then an alignment when a reference was given, then the signature, so the caller
gets the best available signal without having to choose.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import dnaio

from . import primers as primer_qc
from .primer_data import primers as snapshot_primers

DEFAULT_SIGNATURE_MAX_READS = 1_000
DEFAULT_MIN_MOTIFS = 2
DEFAULT_SIGNATURE_MISMATCHES = 1

# Conserved 16S stretches in E. coli numbering. Motif sequences are taken from the
# packaged probeBase snapshot: every primer whose position overlaps one of these
# windows contributes its sequence, deduplicated.
CONSERVED_WINDOWS: tuple[tuple[int, int], ...] = (
    (338, 357),
    (515, 536),
    (787, 808),
    (907, 926),
    (968, 986),
    (1100, 1110),
    (1392, 1406),
)

METHODS = ("auto", "primer", "signature", "alignment")


def _parse_position(position: str | None) -> tuple[int, int] | None:
    if not position:
        return None
    parts = position.replace(" ", "").split("-")
    if len(parts) != 2 or not all(part.isdigit() for part in parts):
        return None
    start, end = int(parts[0]), int(parts[1])
    return (start, end) if start <= end else (end, start)


def _overlaps_window(bounds: tuple[int, int], window: tuple[int, int]) -> bool:
    return bounds[0] <= window[1] and window[0] <= bounds[1]


def conserved_motifs() -> tuple[tuple[str, str], ...]:
    """Conserved-region motifs as (label, IUPAC sequence), deduplicated by sequence."""
    seen: dict[str, str] = {}
    for primer in snapshot_primers():
        bounds = _parse_position(primer.position)
        if bounds is None:
            continue
        if not any(_overlaps_window(bounds, window) for window in CONSERVED_WINDOWS):
            continue
        label = f"{bounds[0]}-{bounds[1]}"
        seen.setdefault(primer.seq.upper(), label)
    return tuple(
        (label, sequence) for sequence, label in sorted(seen.items(), key=lambda item: item[1])
    )


@dataclass(frozen=True)
class SignatureReport:
    """Per-file conserved-motif summary."""

    path: str
    reads_examined: int
    reads_with_signature: int
    rate: float
    mean_motifs: float
    min_motifs: int
    max_mismatches: int

    @property
    def call(self) -> str:
        if self.reads_examined == 0:
            return "unknown"
        return "16S" if self.rate >= 0.5 else "not_16S"


def signature_report(
    path: str | Path,
    *,
    max_reads: int = DEFAULT_SIGNATURE_MAX_READS,
    min_motifs: int = DEFAULT_MIN_MOTIFS,
    max_mismatches: int = DEFAULT_SIGNATURE_MISMATCHES,
    motifs: tuple[tuple[str, str], ...] | None = None,
) -> SignatureReport:
    """Count reads carrying at least `min_motifs` distinct conserved 16S motifs."""
    table = motifs if motifs is not None else conserved_motifs()
    reads = 0
    with_signature = 0
    motif_total = 0

    with dnaio.open(str(path)) as handle:
        for record in handle:
            if reads >= max_reads:
                break
            reads += 1
            found = primer_qc.find_motifs(record.sequence, table, max_mismatches=max_mismatches)
            motif_total += len(found)
            if len(found) >= min_motifs:
                with_signature += 1

    return SignatureReport(
        path=str(path),
        reads_examined=reads,
        reads_with_signature=with_signature,
        rate=with_signature / reads if reads else 0.0,
        mean_motifs=motif_total / reads if reads else 0.0,
        min_motifs=min_motifs,
        max_mismatches=max_mismatches,
    )


@dataclass(frozen=True)
class AlignmentReport:
    """How many reads align to a reference, at or above an identity floor."""

    reference: str
    reads_examined: int
    hits: int
    rate: float
    min_identity: float


# The identity a read needs to be kept as 16S, matching `alignment_report`'s own default.
DEFAULT_MIN_IDENTITY = 0.8


def filter_reads_to_16s(
    reads: str | Path,
    *,
    udb: str | Path,
    out_path: str | Path,
    min_identity: float = DEFAULT_MIN_IDENTITY,
    threads: int = 1,
    runner: object | None = None,
    binary: str = "vsearch",
    tmp_dir: str | Path | None = None,
) -> dict[str, object]:
    """Keep the reads that align to 16S and drop the rest, and say how many of each.

    A run-level check answers "is this run 16S", not "is this read 16S". A multilocus library
    passes the run check while carrying ITS, 18S or COI reads (the legacy tree said exactly
    this), and a mostly-16S run can still hold a minority of something else. Those reads
    become features of their own if they reach the denoiser, so they are removed here, before
    the feature stages: the run is aligned whole, the hits are read off the UC file, and the
    original reads are re-streamed so the FASTQ (and its qualities) is preserved for the
    engine.

    The whole file is aligned, so this is the most expensive step in the pipeline; it is
    opt-in (`run --read-filter`) and the batch turns it on.
    """
    import gzip
    import tempfile

    import dnaio

    if tmp_dir is not None:
        Path(tmp_dir).mkdir(parents=True, exist_ok=True)
    with (
        tempfile.TemporaryDirectory(dir=tmp_dir) if tmp_dir else tempfile.TemporaryDirectory()
    ) as folder:
        uc = Path(folder) / "filter.uc"
        report = alignment_report(
            reads,
            udb=udb,
            min_identity=min_identity,
            max_reads=None,
            threads=threads,
            runner=runner,
            binary=binary,
            keep_uc=uc,
            tmp_dir=tmp_dir,
        )
        # Read the hits straight off the UC file. Two reasons not to go through the placement
        # parser: it needs a CIGAR it can turn into coordinates (measured on PRJEB102573, only
        # 391 of 722 real hits parsed, because the rest carried insertion operations), and the
        # filter only needs the label and the identity.
        matched: set[str] = set()
        with open(uc, encoding="utf-8") as handle:
            for line in handle:
                fields = line.split("\t")
                if len(fields) < 9 or fields[0] != "H":
                    continue
                try:
                    identity = float(fields[3])
                except ValueError:
                    continue
                # vsearch reports identity as a percentage and takes `--id` as a fraction.
                if identity >= min_identity * 100 - 1e-9:
                    matched.add(fields[8].strip())
    target = Path(out_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(target).endswith(".gz") else open
    kept = total = 0
    missing_quality = 0
    with dnaio.open(str(reads)) as source, opener(target, "wt") as sink:
        for record in source:
            total += 1
            # vsearch labels a query with the first token of the header; dnaio gives the whole
            # header, suffix and all ("ERR1 1:N:0:ATCACG"). Comparing the two directly kept
            # nothing at all on a real study (measured: 0 of 761 reads, with 722 hits in the UC).
            if record.name.split(" ", 1)[0] not in matched:
                continue
            if not record.qualities:
                # A FASTQ record without qualities is not a FASTQ the engine can read. Rare
                # (an archive occasionally serves a file with empty quality strings), and it
                # is recorded rather than written out as an invalid record.
                missing_quality += 1
                continue
            kept += 1
            sink.write(f"@{record.name}\n{record.sequence}\n+\n{record.qualities}\n")
    result = {
        "reads": total,
        "kept": kept,
        "share": (kept / total) if total else 0.0,
        "method": f"{binary} --usearch_global --id {min_identity:.2f}",
        "output": str(target),
        "identity_rate": report.rate,
    }
    if missing_quality:
        result["records_without_qualities"] = missing_quality
    if kept == total and total:
        # Nothing was dropped, so the copy is just a copy: hand back the original and save the
        # disk. On PRJEB102573 this was a full second copy of every study's reads.
        target.unlink(missing_ok=True)
        result["output"] = str(reads)
        result["note"] = "nothing was dropped, so the unfiltered reads are used as they are"
        return result
    if kept == 0:
        # An empty FASTQ is a file the engine cannot denoise (measured: dada2 fails per core
        # with a message that names its own function, not the file). Better to leave the
        # caller with the unfiltered reads than to hand over nothing, so the file is removed,
        # the result points back at the reads that were kept, and the note says what happened.
        target.unlink(missing_ok=True)
        result["output"] = str(reads)
        result["note"] = "no reads aligned to the reference; the unfiltered reads were kept"
    return result


def alignment_report(
    reads: str | Path,
    *,
    udb: str | Path,
    min_identity: float = 0.8,
    max_reads: int | None = None,
    threads: int = 1,
    runner: object | None = None,
    binary: str = "vsearch",
    keep_uc: str | Path | None = None,
    tmp_dir: str | Path | None = None,
) -> AlignmentReport:
    """Align the reads to a reference UDB and measure the hit rate.

    A read is a hit when a global alignment meets `min_identity`; a read with no hit counts
    against the rate, and a missing or failing binary raises rather than guessing. The
    reference is whatever UDB is handed over: a **full-length** 16S reference detects a read
    anywhere in the gene, which is why it is the right one for this check.

    `max_reads` caps the sample. It matters: a hit *rate* needs a sample, not a census, and
    `vsearch --usearch_global` has no read cap of its own, so without one this aligns the
    whole FASTQ against the whole reference for every run. Measured on a real V3-V4 run
    (301 bp reads, gsr-full 647 MB UDB) one uncapped file ran for more than 20 minutes.
    """
    import tempfile

    from ..engines import subprocess_runner
    from ..errors import EngineError

    run = runner or subprocess_runner
    if tmp_dir is not None:
        Path(tmp_dir).mkdir(parents=True, exist_ok=True)
    # Where the intermediates go. The default (the process temp dir) is node-local on a cluster
    # and twenty-four tasks filled it: the error was Errno 28 at a temp write, which says
    # nothing about which filesystem ran out. A caller that knows a bigger filesystem (the one
    # holding the run) passes it here.
    with (
        tempfile.TemporaryDirectory(dir=tmp_dir) if tmp_dir else tempfile.TemporaryDirectory()
    ) as folder:
        hits_path = Path(folder) / "alignment.uc"
        source = reads
        if max_reads is not None:
            sample = Path(folder) / "sample.fastq"
            with dnaio.open(str(reads)) as handle, open(sample, "w") as out:
                for index, record in enumerate(handle):
                    if index >= max_reads:
                        break
                    out.write(f"@{record.name}\n{record.sequence}\n+\n{record.qualities}\n")
            source = sample
        argv = [
            binary,
            "--usearch_global",
            str(source),
            "--db",
            str(udb),
            "--id",
            f"{min_identity:.2f}",
            "--uc",
            str(hits_path),
            # Both strands: the question here is "is this read 16S at all", and a library whose
            # reads come back reverse-complemented (an R1/R2 swap, a differently oriented
            # prep) is still 16S. Searching one strand called those runs not_16S.
            "--strand",
            "both",
            "--threads",
            str(threads),
            "--quiet",
        ]
        code, out, err = run(argv)  # type: ignore[operator]
        if code != 0:
            raise EngineError(f"vsearch alignment failed ({code}): {(err or out).strip()[:200]}")
        # The UC carries every placement, so a caller that wants them (the region call reads
        # the anchored span off them) does not have to align a second time.
        if keep_uc is not None:
            Path(keep_uc).write_bytes(hits_path.read_bytes())
        hits = misses = 0
        for line in hits_path.read_text().splitlines():
            record = line.split("\t", 1)[0]
            if record == "H":
                hits += 1
            elif record == "N":
                misses += 1
    examined = hits + misses
    return AlignmentReport(
        reference=str(udb),
        reads_examined=examined,
        hits=hits,
        rate=(hits / examined) if examined else 0.0,
        min_identity=min_identity,
    )


@dataclass(frozen=True)
class IdentityCall:
    """The marker call, the method that produced it, and the reasons.

    `call` names the marker when the evidence supports it (`16S`), its negation when it does
    not (`not_16S`), and `unknown` when the evidence cannot decide.
    """

    method: str
    call: str  # "<marker>", "not_<marker>" or "unknown"
    rate: float
    evidence: tuple[str, ...]
    marker: str = "16S"
    # Set when the call rested on primer evidence alone: the marker is asserted by the
    # primer sites and not confirmed by an alignment against a reference. A reader (and
    # the release) should treat a primer-only call as weaker than an alignment-backed one.
    warning: str | None = None


def identity_call(
    *,
    primer_report: primer_qc.PrimerReport | None = None,
    signature: SignatureReport | None = None,
    alignment: AlignmentReport | None = None,
    method: str = "auto",
    min_rate: float = 0.5,
    marker: str = "16S",
) -> IdentityCall:
    """Decide whether the material is the expected marker, using the requested method.

    The call is relative to `marker`: a positive call is the marker's own name, a negative
    call is `not_<marker>`.

    `auto` prefers the strongest evidence available: primers, then an alignment to a
    reference (the most robust for primer-less or trimmed libraries), then the conserved
    motif signature, which is a heuristic and is kept as the last resort.
    """
    if method not in METHODS:
        raise ValueError(f"unknown method {method!r}; expected one of {', '.join(METHODS)}")
    positive = marker
    negative = f"not_{marker}"
    fallback: str | None = None
    evidence: tuple[str, ...]

    if method == "auto":
        primer_rate = primer_report.anchored_rate if primer_report is not None else 0.0
        if primer_report is not None and primer_rate >= min_rate:
            method = "primer"
        elif alignment is not None:
            method = "alignment"
            fallback = (
                f"auto chose the alignment: anchored primer rate {primer_rate:.1%} "
                f"is below the {min_rate:.0%} threshold"
            )
        elif signature is not None:
            method = "signature"
            fallback = "auto chose the signature: no primer evidence and no reference to align to"
        else:
            method = "primer"

    if method == "alignment":
        if alignment is None:
            raise ValueError("alignment method needs an alignment report")
        rate = alignment.rate
        if alignment.reads_examined == 0:
            call = "unknown"
        else:
            call = positive if rate >= min_rate else negative
        evidence = (
            f"method=alignment against {alignment.reference}",
            f"aligned at >={alignment.min_identity:.0%} identity: "
            f"{alignment.hits}/{alignment.reads_examined} reads ({rate:.1%})",
        )
        if fallback is not None:
            evidence += (fallback,)
        return IdentityCall(
            method="alignment", call=call, rate=rate, evidence=evidence, marker=marker
        )

    if method == "primer":
        if primer_report is None:
            raise ValueError("primer method needs a primer report")
        rate = primer_report.anchored_rate
        if primer_report.reads_examined == 0:
            call = "unknown"
        else:
            call = positive if rate >= min_rate else negative
        evidence = (
            f"method=primer (state {primer_report.primer_state})",
            f"anchored primer rate {rate:.1%} vs minimum {min_rate:.0%}",
        )
        if primer_report.primer_state == "trimmed":
            evidence += (
                "primers are absent from the read ends, so primer evidence cannot "
                "confirm 16S here; use --16s-method signature for trimmed libraries",
            )
        warning = None
        if call in (positive, negative):
            warning = (
                f"{marker} identity rests on primer evidence only; it is not confirmed "
                "by an alignment against a reference"
            )
            evidence += (warning,)
        return IdentityCall(
            method="primer", call=call, rate=rate, evidence=evidence, marker=marker,
            warning=warning,
        )

    if signature is None:
        raise ValueError("signature method needs a signature report")
    rate = signature.rate
    call = (positive if rate >= min_rate else negative) if signature.reads_examined else "unknown"
    evidence = (
        f"method=signature ({len(conserved_motifs())} conserved motifs, "
        f">= {signature.min_motifs} required)",
        f"reads carrying the signature {signature.reads_with_signature}/"
        f"{signature.reads_examined} ({rate:.1%})",
        f"mean motifs per read {signature.mean_motifs:.1f}",
    )
    if fallback is not None:
        evidence += (fallback,)
    return IdentityCall(method="signature", call=call, rate=rate, evidence=evidence, marker=marker)
