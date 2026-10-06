"""Pass/fail gate over the QC reports.

Rates are data; a pipeline needs decisions. Every check reports a status and the
number behind it, so a failure can be argued with instead of just obeyed. Statuses
are `pass`, `warn` and `fail`; a run fails only when at least one check fails.

Thresholds are explicit and overridable on the command line.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .identity import IdentityCall
from .marker import resolve_marker
from .primers import PrimerReport
from .reads import ReadStats
from .subfragment import expected_amplicon

PASS = "pass"
WARN = "warn"
FAIL = "fail"


@dataclass(frozen=True)
class Thresholds:
    """Gate thresholds, chosen to be sane defaults rather than universal truths."""

    min_marker_rate: float = 0.5
    min_reads: int = 100
    phix_fail: float = 0.01
    adapter_warn: float = 0.05
    q30_warn: float = 0.70
    n_rate_warn: float = 0.01
    poly_g_warn: float = 0.10


@dataclass(frozen=True)
class Check:
    name: str
    status: str
    detail: str
    # When True this condition disqualifies the sample, even though the status is a warn.
    # Samples are dropped individually; a study is never blocked or split for them.
    drop: bool = False


# How far a median read may pass the region's expected maximum before the check warns. An
# amplicon length is a range, and merging or trimming moves the observed length by a little.
AMPLICON_READ_SLACK = 50


@dataclass(frozen=True)
class GateResult:
    checks: tuple[Check, ...] = field(default_factory=tuple)

    @property
    def passed(self) -> bool:
        return all(check.status != FAIL for check in self.checks)

    @property
    def failed(self) -> tuple[Check, ...]:
        return tuple(check for check in self.checks if check.status == FAIL)

    @property
    def warned(self) -> tuple[Check, ...]:
        return tuple(check for check in self.checks if check.status == WARN)


# A region call has to be measured to be believed. Primer or span evidence carries a
# confidence; below this the call is a guess and must not cost a sample its place.
REGION_MIN_CONFIDENCE = 0.5


def region_is_confident(
    labels: tuple[str, ...] | None = None, confidence: float | None = None
) -> bool:
    """Whether a region call is trustworthy enough to judge amplicon length against.

    Three conditions, all required:

    - the measured confidence, when given, is at least `REGION_MIN_CONFIDENCE`
    - there is exactly one label, so the call is not a set of alternatives
    - the label is not `region unknown`

    An audit on 2026-09-23 found 106 of 195 runs carrying more than one cohort label,
    57 mentioning `region unknown`, and 18 percent with no usable band at all. A
    length check against a call that fails any condition must never drop a sample.
    """
    if confidence is not None and confidence < REGION_MIN_CONFIDENCE:
        return False
    if labels is None:
        # No label set to argue with: an explicit, strong measured confidence is enough.
        return confidence is not None and confidence >= REGION_MIN_CONFIDENCE
    known = [name for name in labels if name and name.strip().lower() != "region unknown"]
    return len(known) == 1 and len(known) == len(labels)


def evaluate(
    *,
    identity: IdentityCall,
    primer_report: PrimerReport | None = None,
    read_stats: ReadStats | None = None,
    thresholds: Thresholds | None = None,
    gene_report: object | None = None,
    fingerprint: object | None = None,
    region_labels: tuple[str, ...] | None = None,
    region_confidence: float | None = None,
) -> GateResult:
    """Run every check and collect the outcome."""
    limits = thresholds or Thresholds()
    checks: list[Check] = []

    if read_stats is not None:
        thin = read_stats.reads_examined < limits.min_reads
        status = WARN if thin else PASS
        checks.append(
            Check(
                "reads sampled",
                status,
                f"{read_stats.reads_examined} reads (minimum {limits.min_reads})",
                drop=thin,
            )
        )
        if read_stats.q30_rate is not None:
            status = PASS if read_stats.q30_rate >= limits.q30_warn else WARN
            checks.append(
                Check(
                    "base quality",
                    status,
                    f"Q30 {read_stats.q30_rate:.1%} (warn below {limits.q30_warn:.0%}), "
                    f"mean Q {read_stats.mean_quality:.1f}",
                )
            )
        status = PASS if read_stats.n_rate <= limits.n_rate_warn else WARN
        checks.append(
            Check(
                "ambiguous bases",
                status,
                f"N {read_stats.n_rate:.2%} (warn above {limits.n_rate_warn:.0%})",
            )
        )

    # The call is relative to the marker the run was expected to be: the marker's own name is
    # a pass, its negation `not_<marker>` a fail, and "unknown" a warn (qc/marker.py carries
    # each marker's own rules). A run of a different marker is not a failed run of this one.
    rules = resolve_marker(getattr(identity, "marker", None))
    if identity.call == "unknown":
        status = WARN
    elif identity.call == rules.label:
        status = PASS
    else:
        status = FAIL
    checks.append(
        Check(
            f"{rules.label} identity",
            status,
            f"{identity.call} via {identity.method} ({identity.rate:.1%})",
        )
    )

    # The region call and the reads have to agree about how long the fragment is. A read
    # cannot be longer than the fragment it was cut from, so a median length above the region's
    # expected maximum means one of the two is wrong (a region called for a fragment these
    # reads cannot be). The other direction is not an error: a single-end read is shorter than
    # its amplicon, which is normal.
    region = getattr(gene_report, "subfragment", None) if gene_report is not None else None
    if read_stats is not None and region:
        bounds = expected_amplicon(region)
        if bounds is not None:
            ceiling = bounds[1] + AMPLICON_READ_SLACK
            over = float(read_stats.length_median) > ceiling
            measured = (
                region_confidence
                if region_confidence is not None
                else getattr(gene_report, "subfragment_confidence", None)
            )
            confident = region_is_confident(region_labels, measured)
            checks.append(
                Check(
                    "amplicon length",
                    WARN if over else PASS,
                    f"{region} expects {bounds[0]}-{bounds[1]} bp; median read "
                    f"{read_stats.length_median:.0f} bp"
                    + (
                        " (longer than the fragment: the region call and the reads disagree)"
                        if over and confident
                        else " (region label not confident: warned, not dropped)"
                        if over
                        else ""
                    ),
                    drop=over and confident,
                )
            )

    if identity.method == "primer" and primer_report is not None:
        state = primer_report.primer_state
        checks.append(
            Check(
                "primer state",
                PASS if state == "present" else WARN,
                f"{state}"
                + (
                    "; trimmed reads cannot be confirmed by primer evidence"
                    if state == "trimmed"
                    else ""
                ),
            )
        )

    if primer_report is not None and primer_report.contamination:
        phix = primer_report.contamination.get("PhiX", 0.0)
        checks.append(
            Check(
                "PhiX",
                FAIL if phix > limits.phix_fail else PASS,
                f"{phix:.2%} (fails above {limits.phix_fail:.0%})",
            )
        )
        worst_name = ""
        worst_rate = 0.0
        for name, rate in primer_report.contamination.items():
            if name == "PhiX":
                continue
            if rate > worst_rate:
                worst_name, worst_rate = name, rate
        if worst_name:
            checks.append(
                Check(
                    "adapter read-through",
                    WARN if worst_rate > limits.adapter_warn else PASS,
                    f"{worst_name} {worst_rate:.1%} (warn above {limits.adapter_warn:.0%})",
                )
            )

    # A poly-G signature is two-channel SBS chemistry (NextSeq/NovaSeq/MiniSeq) showing
    # through the reads; it is a chemistry observation, not an error, so it warns (QC-7).
    poly_g = getattr(fingerprint, "poly_g_rate", None)
    if poly_g is not None:
        checks.append(
            Check(
                "poly-G signature",
                WARN if poly_g > limits.poly_g_warn else PASS,
                f"{poly_g:.1%} reads end in a G-run "
                f"(two-channel SBS hint, warn above {limits.poly_g_warn:.0%})",
            )
        )

    # A subfragment label the mean read length contradicts is a wrong-region claim or a
    # bad merge, so it is a warn (QC-4). The gene report carries both numbers.
    subfragment = getattr(gene_report, "subfragment", None)
    if gene_report is not None and subfragment:
        matches = getattr(gene_report, "length_matches_region", None)
        expected = getattr(gene_report, "expected_length", None)
        span = f"{expected[0]}-{expected[1]}" if expected else "unknown"
        mean = getattr(gene_report, "mean_length", 0.0)
        checks.append(
            Check(
                "amplicon length",
                PASS if matches else WARN,
                f"{subfragment}: mean {mean:.0f} bp vs expected {span}",
            )
        )

    return GateResult(checks=tuple(checks))


# ---------------------------------------------------------------------------
# Sample-level disposition. A study is never blocked or split for a sample-level
# reason: bad samples are dropped, the study continues with the survivors.
# ---------------------------------------------------------------------------

KEEP = "keep"
DROP = "drop"


def disposition(result: GateResult) -> tuple[str, str]:
    """Decide one sample: keep it or drop it, with the reason.

    A sample is dropped when a check fails, or when a check is flagged as
    disqualifying even though its status is a warn (a read longer than its own
    fragment, too few reads). Everything else is a warning and the sample stays.
    """
    for check in result.checks:
        if check.drop and check.status != PASS:
            return DROP, f"{check.name}: {check.detail}"
    for check in result.failed:
        return DROP, f"{check.name}: {check.detail}"
    return KEEP, ""


def study_summary(dispositions: list[tuple[str, str]]) -> dict:
    """Roll sample dispositions up to a study without splitting it.

    A study is kept whenever at least one sample survives. The only study-level
    outcome is total loss, and then the reason is the union of sample reasons.
    """
    kept = [d for d, _ in dispositions if d == KEEP]
    dropped = [reason for d, reason in dispositions if d == DROP]
    by_reason: dict[str, int] = {}
    for reason in dropped:
        head = reason.split(":", 1)[0]
        by_reason[head] = by_reason.get(head, 0) + 1
    return {
        "samples": len(dispositions),
        "kept": len(kept),
        "dropped": len(dropped),
        "dropped_by_check": by_reason,
        "study_blocked": len(kept) == 0,
    }
