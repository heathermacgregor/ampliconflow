"""Comparability checks for measured exposure values across cohorts.

A metal value is only comparable with another value in the same operational class: aqua regia and
EPA 3051 are pseudo-total, HF total is total, and Mehlich-3, DTPA and coded extractable methods are
labile pools. Two totals from different procedures may still differ because recovery depends on the
matrix, and a labile value is conditional on the extractant and the pH of the soil it came from.
This module makes those assumptions explicit and checkable rather than leaving them to prose.

Three checks, each of which has cost a real analysis somewhere:

 1. ``check_units`` flags a cohort whose median is far from the cross-cohort median for the same
    element, which is what a percent-versus-g/kg mismatch looks like in practice.
 2. ``check_classes`` flags an element measured in more than one operational class across cohorts,
    because those values may be reported side by side but must not be pooled into one estimate.
 3. ``check_ranges`` flags cohort pairs whose interquartile ranges barely overlap, since even in a
    shared class such a pair carries little information about the other.

``poolable_groups`` returns, per element, the cohorts that share a class and may therefore enter a
common estimate. ``comparability_report`` renders everything as markdown for a release.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

METHOD_CLASS: dict[str, str] = {
    "aqua regia": "pseudo-total",
    "epa 3051": "pseudo-total",
    "hno3-hclo4": "pseudo-total",
    "hf total": "total",
    "xrf": "total",
    "mehlich-3": "extractable",
    "dtpa": "extractable",
    "edta": "extractable",
    "cacl2": "extractable",
    "bcr": "extractable",
    "dgt": "labile (passive sampler)",
}

SCALE_RATIO = 5.0
MIN_OVERLAP = 0.25


@dataclass(frozen=True)
class ElementRecord:
    """One cohort-element measurement summary."""

    cohort: str
    element: str
    method: str
    unit: str
    n: int
    median: float
    q25: float
    q75: float

    @property
    def method_class(self) -> str:
        return classify(self.method)


@dataclass(frozen=True)
class Finding:
    severity: str
    check: str
    scope: str
    detail: str

    def as_line(self) -> str:
        return f"- **{self.severity}** [{self.check}] {self.scope}: {self.detail}"


def classify(method: str) -> str:
    """Map a method label to its operational class, or 'unclassified' when unknown."""
    key = method.strip().lower()
    if key in METHOD_CLASS:
        return METHOD_CLASS[key]
    for name, cls in METHOD_CLASS.items():
        if name in key:
            return cls
    # labels that name a pool without naming a reagent: the class is known, the procedure is not
    if "pseudo" in key:
        return "pseudo-total"
    if "total" in key:
        return "total"
    if "available" in key or "extractable" in key or "labile" in key:
        return "extractable"
    return "unclassified"


def check_units(records: Iterable[ElementRecord]) -> list[Finding]:
    """Flag a cohort whose median is more than SCALE_RATIO away from the cross-cohort median."""
    findings: list[Finding] = []
    by_element: dict[str, list[ElementRecord]] = {}
    for r in records:
        by_element.setdefault(r.element, []).append(r)
    for element, group in by_element.items():
        if len(group) < 2:
            continue
        for r in group:
            if r.median <= 0:
                continue
            others = sorted(o.median for o in group if o is not r and o.median > 0)
            if not others:
                continue
            # compare against the other cohorts rather than against a pooled median, so that two
            # cohorts on different scales flag each other in both directions
            reference = others[len(others) // 2]
            ratio = r.median / reference
            mid = reference
            if ratio > SCALE_RATIO or ratio < 1 / SCALE_RATIO:
                findings.append(Finding(
                    "high", "unit/scale", f"{r.cohort}/{element}",
                    f"median {r.median:.3g} against the other cohorts' {mid:.3g} "
                    f"(ratio {ratio:.2f}); check the unit before comparing"))
    return findings


def named_reagent(method: str) -> bool:
    """True when the label names a reagent or procedure this module recognises."""
    key = method.strip().lower()
    return any(name in key for name in METHOD_CLASS)


def check_named_reagents(records: Iterable[ElementRecord]) -> list[Finding]:
    """Flag a class that is known but whose reagent is not named, which blocks interpretation."""
    findings: list[Finding] = []
    seen: set[tuple[str, str]] = set()
    for r in records:
        if r.method_class == "unclassified" or named_reagent(r.method):
            continue
        key = (r.cohort, r.element)
        if key in seen:
            continue
        seen.add(key)
        findings.append(Finding(
            "medium", "reagent not named", f"{r.cohort}/{r.element}",
            f"method '{r.method}' fixes the class ({r.method_class}) but not the procedure"))
    return findings


def check_classes(records: Iterable[ElementRecord]) -> list[Finding]:
    """Flag an element measured in more than one operational class across cohorts."""
    findings: list[Finding] = []
    by_element: dict[str, set[str]] = {}
    for r in records:
        by_element.setdefault(r.element, set()).add(r.method_class)
    for element, classes in by_element.items():
        if len(classes) > 1:
            findings.append(Finding(
                "high", "method class", f"multiple/{element}",
                "classes present: " + ", ".join(sorted(classes)) +
                "; values may be listed together but pooled only within a class"))
        if "unclassified" in classes:
            findings.append(Finding(
                "medium", "method class", f"multiple/{element}",
                "an unclassified method is present; name the extractant before interpreting it"))
    return findings


def check_ranges(records: Iterable[ElementRecord]) -> list[Finding]:
    """Flag cohort pairs of the same class whose interquartile ranges barely overlap."""
    findings: list[Finding] = []
    by_element: dict[str, list[ElementRecord]] = {}
    for r in records:
        by_element.setdefault(r.element, []).append(r)
    for element, group in by_element.items():
        for cls in {r.method_class for r in group}:
            same = [r for r in group if r.method_class == cls]
            for i, a in enumerate(same):
                for b in same[i + 1:]:
                    lo, hi = max(a.q25, b.q25), min(a.q75, b.q75)
                    span = max(a.q75, b.q75) - min(a.q25, b.q25)
                    fraction = max(0.0, hi - lo) / span if span > 0 else 0.0
                    if fraction < MIN_OVERLAP:
                        findings.append(Finding(
                            "medium", "range overlap", f"{a.cohort} vs {b.cohort}/{element}",
                            f"interquartile overlap {fraction:.2f} within class {cls}; "
                            f"little shared exposure range"))
    return findings


def poolable_groups(records: Iterable[ElementRecord]) -> dict[str, dict[str, list[str]]]:
    """Per element, the cohorts that share an operational class and may share an estimate."""
    groups: dict[str, dict[str, list[str]]] = {}
    for r in records:
        groups.setdefault(r.element, {}).setdefault(r.method_class, [])
        if r.cohort not in groups[r.element][r.method_class]:
            groups[r.element][r.method_class].append(r.cohort)
    return {el: {cls: sorted(cohorts) for cls, cohorts in classes.items()}
            for el, classes in sorted(groups.items())}


def comparability_report(records: Sequence[ElementRecord]) -> str:
    """Markdown summary of the checks and of what may be pooled."""
    findings = (check_units(records) + check_classes(records) + check_named_reagents(records)
                + check_ranges(records))
    lines = ["## Exposure comparability", "",
             f"{len(records)} cohort-element records across "
             f"{len({r.cohort for r in records})} cohorts.", ""]
    if findings:
        lines += ["### Findings", ""]
        order = {"high": 0, "medium": 1, "low": 2}
        for f in sorted(findings, key=lambda x: (order.get(x.severity, 3), x.check, x.scope)):
            lines.append(f.as_line())
        lines.append("")
    else:
        lines += ["No comparability findings.", ""]
    lines += ["### Poolable cohorts by element and class", ""]
    for element, classes in poolable_groups(records).items():
        parts = [f"{cls}: {', '.join(cohorts)}" for cls, cohorts in sorted(classes.items())]
        lines.append(f"- **{element}**: " + "; ".join(parts))
    lines.append("")
    return "\n".join(lines)


def records_from_tsv(path: str | Path) -> list[ElementRecord]:
    """Read a cohort-element summary table (cohort, element, method, unit, n, median, q25, q75)."""
    import csv

    required = ("cohort", "element", "method", "unit", "n", "median", "q25", "q75")
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [c for c in required if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"{path}: missing columns {missing}")
        out = []
        for row in reader:
            out.append(ElementRecord(
                cohort=row["cohort"], element=row["element"], method=row["method"],
                unit=row["unit"], n=int(float(row["n"])), median=float(row["median"]),
                q25=float(row["q25"]), q75=float(row["q75"])))
    return out


def main(argv: Sequence[str] | None = None) -> int:
    """Print the comparability report for a cohort-element summary table."""
    parser = argparse.ArgumentParser(
        description="Score measured exposure values for comparability across cohorts.")
    parser.add_argument("summary", help="TSV with cohort, element, method, unit, n, median, q25, q75")
    parser.add_argument("--out", help="write the markdown report here instead of stdout")
    args = parser.parse_args(argv)
    report = comparability_report(records_from_tsv(args.summary))
    if args.out:
        Path(args.out).write_text(report + "\n", encoding="utf-8")
        print(f"written {args.out}")
    else:
        print(report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
