"""Method cohorts: never average across different methods.

A study can mix methods. Some runs may be V3-V4 with one primer pair and some V4 with
another; part of a project may be 16S and another part 18S; instruments and library
preparations can differ between runs in the same BioProject. Our verdicts are per run,
which means a study is a container of runs whose methods may differ, and treating it as
one unit would compare unlike things.

This module groups runs by method signature and reports the mixture, so later steps can
analyse within one group, restrict to a shared group, or refuse to proceed. The public
consequences are: a filter matches runs, not studies; a study whose runs differ is
reported as mixed with the split; and downstream comparisons default to within-group.

The key is built from what we can detect today: target gene, subfragment and the primer
names that were actually anchored. Platform, instrument chemistry and library preparation
join the key once the metadata layer carries them per run (docs/metadata-plan.md).

Origin: new. The legacy pipeline assumed one method per project.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

from ..models import QcVerdict

DEFAULT_MIN_SHARE = 0.10


@dataclass(frozen=True)
class MethodKey:
    """What makes two runs comparable."""

    target_gene: str
    subfragment: str | None
    platform: str | None = None
    chemistry: str | None = None

    # Ribosomal markers have an amplicon region; ITS and protein-coding markers do not, and
    # naming them "region unknown" invents a dimension that does not exist.
    RIBOSOMAL = ("16S", "18S", "23S")

    @property
    def has_region(self) -> bool:
        return (self.target_gene or "") in self.RIBOSOMAL

    @property
    def label(self) -> str:
        gene = self.target_gene or "unknown"
        if not self.has_region:
            return gene
        region = self.subfragment or "region unknown"
        platform = f" on {self.platform}" if self.platform else ""
        chemistry = f" [{self.chemistry}]" if self.chemistry else ""
        return f"{gene} {region}{platform}{chemistry}"

    @property
    def region_label(self) -> str:
        """Gene and region only: what names a table, a sequence file and the release region.

        Platform and chemistry stay out. They are properties of the instrument and the
        library, not of the region, and letting them into the name made one region look like
        several in the corpus (PRJEB100807 read as `v4` and `v4-short-read-...`: one region
        wearing two names). They stay on the group, to tell two groups that share a region
        apart only where that is needed.
        """
        gene = self.target_gene or "unknown"
        if not self.has_region:
            return gene
        return f"{gene} {self.subfragment or 'region unknown'}"

    @property
    def platform_label(self) -> str | None:
        """The instrument and library description, or None when neither is known."""
        parts = [part for part in (self.platform, self.chemistry) if part]
        return " / ".join(parts) if parts else None


# A chemistry the archive declares is evidence about the library; a chemistry read off the
# bases is a guess about the instrument, and two guesses splitting one study was measured on
# the Lawrencium run (PRJEB106345: 4 groups, two of them nothing but fingerprint classes).
DECLARED_CHEMISTRY_SOURCE = "archive"


def declared_chemistry(verdict: QcVerdict) -> str | None:
    """The run's chemistry when the archive declared it; None for a read fingerprint."""
    if not verdict.chemistry:
        return None
    source = verdict.chemistry_source
    if source is None:  # a verdict from before the source was recorded: assume declared
        return verdict.chemistry
    return verdict.chemistry if str(source).startswith(DECLARED_CHEMISTRY_SOURCE) else None


def fingerprint_chemistry(verdict: QcVerdict) -> str | None:
    """The run's chemistry when it came from the reads, for the record rather than the key."""
    if not verdict.chemistry:
        return None
    source = verdict.chemistry_source
    if source is None:
        return None
    return None if str(source).startswith(DECLARED_CHEMISTRY_SOURCE) else verdict.chemistry


def method_key(verdict: QcVerdict) -> MethodKey:
    """The method signature of one run verdict: the region, not the primer spelling.

    Grouping by the primer *names* fragmented one real method into several: the snapshot
    carries many aliases for the same physical primer (517F, 518F, U515F, ...) and each run
    detects a different subset, so a V4 study looked like six methods. The region is the
    property that actually decides comparability, so it is the key. The run's own primer list
    stays on the run (`runs.parquet.primers`) and in its QC report.
    """
    gene = verdict.target_gene.value if verdict.target_gene else "unknown"
    return MethodKey(
        target_gene=gene,
        subfragment=verdict.subfragment,
        platform=verdict.platform,
        chemistry=declared_chemistry(verdict),
    )


# A region split has to be worth making. Below these, one group is too small to compare and
# the "split" would manufacture two incompatible tables out of run noise.
MIN_SPLIT_RUNS = 5
MIN_SPLIT_SHARE = 0.15


def _region_split_justified(
    verdicts: list[QcVerdict], groups: dict[MethodKey, list[str]]
) -> tuple[bool, str]:
    """May the inferred region split this study into separate tables?

    Two ways to earn it: the region is declared in the metadata or the paper, or every
    resulting group is large enough that a comparison between them is meaningful. An
    inferred region that fails both is a guess, and a guess must not decide which samples
    can be analysed together.
    """
    total = sum(len(runs) for runs in groups.values())
    if not total:
        return False, "no runs"
    # A declared region was once enough, on its own, to justify any split: one run with a
    # declared V4 and forty inferred V5 runs produced two tables. On PRJEB45286 that left 843
    # of 2090 releases carrying more than one region group and 749 carrying a group of three
    # runs or fewer. A declaration now has to be contradicted by another declaration to
    # outvote the counts.
    declared_regions = {
        verdict.subfragment
        for verdict in verdicts
        if (verdict.subfragment_source or "inferred") == "declared"
    }
    by_region: dict[str | None, int] = defaultdict(int)
    for key, runs in groups.items():
        by_region[key.subfragment] += len(runs)
    small = [region for region, count in by_region.items()
             if count < MIN_SPLIT_RUNS or count / total < MIN_SPLIT_SHARE]
    if len(declared_regions) > 1:
        return True, "two or more regions are declared, so the split is part of the design"
    if small:
        named = ", ".join(f"{region or 'unknown'} {by_region[region]}" for region in small)
        return False, (f"the region is inferred and the split is unbalanced ({named}); "
                       f"one table is kept and the run regions stay on the runs")
    return True, "the region is inferred but every group is large enough to compare"


def group_by_method(
    verdicts: Iterable[QcVerdict],
) -> dict[MethodKey, tuple[str, ...]]:
    """Runs grouped by method signature, in first-seen order, as recorded."""
    groups: dict[MethodKey, list[str]] = defaultdict(list)
    for verdict in verdicts:
        groups[method_key(verdict)].append(verdict.run_accession)
    return {key: tuple(runs) for key, runs in groups.items()}


def table_groups(
    verdicts: Iterable[QcVerdict],
) -> dict[MethodKey, tuple[str, ...]]:
    """The groups that become separate feature tables.

    Regions are the one part of the key that is often inferred rather than recorded, so they
    are the one part that needs a reason. A study that arrives as one method stays one
    method unless the split is declared or balanced; the runs' own regions stay on the runs
    and in the region shares, so no information is lost by keeping one table.
    """
    verdict_list = list(verdicts)
    groups = group_by_method(verdict_list)
    regions = {key.subfragment for key in groups}
    if len(regions) > 1:
        justified, _ = _region_split_justified(verdict_list, groups)
        if not justified:
            merged: dict[MethodKey, list[str]] = defaultdict(list)
            for key, runs in groups.items():
                merged[MethodKey(key.target_gene, None, key.platform, key.chemistry)].extend(runs)
            return {key: tuple(runs) for key, runs in merged.items()}
    return groups


@dataclass(frozen=True)
class CohortReport:
    """The method composition of a study or selection."""

    # The runs' own method signatures, for reporting: region shares and the uncomparable runs
    # come from these.
    groups: dict[MethodKey, tuple[str, ...]]
    total_runs: int
    # The groups that become tables. A region split can be refused, in which case one table
    # holds runs whose reported regions differ.
    tables: dict[MethodKey, tuple[str, ...]] = field(default_factory=dict)
    # True when the runs disagree on a region but the split was refused, and why.
    split_suppressed: bool = False
    split_reason: str | None = None
    # Chemistry read off the bases (label, runs) when the archive declared none. Annotated,
    # never a group: a fingerprint class is a guess about the instrument, not a fact about
    # the library.
    fingerprint_chemistry: tuple[tuple[str, int], ...] = ()

    @property
    def mixed(self) -> bool:
        """Whether this study becomes more than one feature table."""
        return len(self.tables or self.groups) > 1

    @property
    def region_coverage(self) -> float:
        """Share of runs whose region is known. Unknown-region runs are never aggregated
        across a known region, so a low coverage is a comparability limit worth reporting."""
        if not self.total_runs:
            return 0.0
        known = sum(len(runs) for key, runs in self.groups.items() if key.subfragment)
        return known / self.total_runs

    @property
    def dominant(self) -> MethodKey | None:
        if not self.groups:
            return None
        return max(self.groups.items(), key=lambda item: len(item[1]))[0]

    @property
    def dominant_region(self) -> str | None:
        """The region of the largest group: the study's region once its run noise is collapsed.

        A per-run region is an inference, and a study whose runs disagree is still one study.
        The dominant call is what the study is; the per-run calls stay on the runs.
        """
        dominant = self.dominant
        return dominant.subfragment if dominant else None

    def region_shares(self) -> dict[str, float]:
        """Run share per region, so a mixture is reported rather than implied by a file name."""
        if not self.total_runs:
            return {}
        counts: dict[str, int] = defaultdict(int)
        for key, runs in self.groups.items():
            counts[key.subfragment or "region unknown"] += len(runs)
        return {
            region: count / self.total_runs
            for region, count in sorted(counts.items(), key=lambda item: (-item[1], item[0]))
        }

    def shares(self) -> dict[str, float]:
        if not self.total_runs:
            return {}
        return {key.label: len(runs) / self.total_runs for key, runs in self.groups.items()}

    def uncomparable_runs(self, *, min_share: float = DEFAULT_MIN_SHARE) -> tuple[str, ...]:
        """Runs in groups too small to compare against the dominant group.

        These are the runs a study-level comparison would silently distort, so they are
        named rather than dropped.
        """
        if not self.mixed or not self.total_runs:
            return ()
        dominant = self.dominant
        small: list[str] = []
        for key, runs in self.groups.items():
            if key == dominant:
                continue
            if len(runs) / self.total_runs < min_share:
                small.extend(runs)
        return tuple(small)


def cohort_report(verdicts: Iterable[QcVerdict]) -> CohortReport:
    """Summarise the method composition of a set of run verdicts.

    The groups here are the ones that become tables, not the raw method keys. Reporting the raw
    keys let a release say "one table is kept" while listing two groups, so a reader could see
    a split that the pipeline had already refused to make.
    """
    verdict_list = list(verdicts)
    groups = group_by_method(verdict_list)
    tables = table_groups(verdict_list)
    total = sum(len(runs) for runs in groups.values())
    hints: dict[str, int] = {}
    for verdict in verdict_list:
        hint = fingerprint_chemistry(verdict)
        if hint:
            hints[hint] = hints.get(hint, 0) + 1
    suppressed = len(tables) < len(groups)
    reason = None
    if len({key.subfragment for key in groups}) > 1:
        justified, reason = _region_split_justified(verdict_list, groups)
        if justified:
            reason = None
        else:
            suppressed = True
    return CohortReport(
        groups=groups,
        tables=tables,
        total_runs=total,
        split_suppressed=suppressed,
        split_reason=reason,
        fingerprint_chemistry=tuple(sorted(hints.items(), key=lambda item: (-item[1], item[0]))),
    )


def evidence_lines(
    report: CohortReport, *, min_share: float = DEFAULT_MIN_SHARE
) -> tuple[str, ...]:
    """Human-readable summary of the composition, for verdicts and reports."""
    if not report.total_runs:
        return ("no runs to group",)
    tables = report.tables or report.groups
    lines = [
        f"{report.total_runs} runs in {len(tables)} method group(s)"
        + ("; methods differ, do not aggregate" if report.mixed else ""),
    ]
    if report.split_suppressed:
        lines.append(
            "the runs disagree on a region but the split was refused; one table holds them"
        )
    for label, share in sorted(report.shares().items(), key=lambda item: -item[1]):
        lines.append(f"{share:.0%} {label}")
    if report.total_runs and report.region_coverage < 1.0:
        lines.append(
            f"region known for {report.region_coverage:.0%} of runs; unknown-region runs are "
            "never aggregated across a known region"
        )
    if report.fingerprint_chemistry:
        share = sum(count for _, count in report.fingerprint_chemistry) / report.total_runs
        hints = ", ".join(f"{count} {label}" for label, count in report.fingerprint_chemistry)
        lines.append(
            f"chemistry read off the bases for {share:.0%} of runs ({hints}); annotated, "
            "never used to split a method"
        )
    uncomparable = report.uncomparable_runs(min_share=min_share)
    if uncomparable:
        lines.append(
            f"{len(uncomparable)} run(s) sit in groups below {min_share:.0%} of the study "
            f"and cannot be compared directly: {', '.join(uncomparable[:5])}"
        )
    return tuple(lines)


def group_ids(keys: Sequence[MethodKey]) -> dict[MethodKey, str]:
    """A table, directory and file id per method group: the region, and the platform only
    when two groups share one region.

    Platform and chemistry are real properties of a library, so two groups that share a region
    stay two tables. They must not be read as two regions, so the region leads the id and the
    platform appears only where it is needed to tell the two apart.
    """
    ids: dict[MethodKey, str] = {}
    for key in keys:
        region = key.region_label
        shared = sum(1 for other in keys if other.region_label == region) > 1
        platform = key.platform_label
        ids[key] = f"{region} [{platform}]" if shared and platform else region
    return ids
