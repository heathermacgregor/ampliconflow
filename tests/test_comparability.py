"""Tests for the exposure comparability checks."""

from ampliconflow.publish.comparability import (
    ElementRecord,
    check_classes,
    check_ranges,
    check_named_reagents,
    check_units,
    classify,
    comparability_report,
    poolable_groups,
)


def rec(cohort, element, method, median, q25, q75, unit="mg/kg", n=100):
    return ElementRecord(cohort=cohort, element=element, method=method, unit=unit, n=n,
                         median=median, q25=q25, q75=q75)


def test_classify_known_and_unknown():
    assert classify("aqua regia") == "pseudo-total"
    assert classify("HF total") == "total"
    assert classify("Mehlich-3") == "extractable"
    assert classify("something nobody named") == "unclassified"
    # a pool named without a reagent keeps its class but flags the missing procedure
    assert classify("total, digestion undocumented") == "total"
    assert classify("available, extractant undocumented") == "extractable"


def test_unit_scale_catches_percent_against_grams_per_kg():
    records = [
        rec("LUCAS", "clay", "aqua regia", median=20.0, q25=10.0, q75=30.0),
        rec("RMQS", "clay", "HF total", median=213.0, q25=80.0, q75=503.0),
    ]
    findings = check_units(records)
    assert any("ratio" in f.detail for f in findings)
    assert {f.scope for f in findings} == {"LUCAS/clay", "RMQS/clay"}


def test_unit_check_silent_when_scales_agree():
    records = [
        rec("A", "Cu", "aqua regia", median=12.0, q25=8.0, q75=18.0),
        rec("B", "Cu", "aqua regia", median=14.0, q25=9.0, q75=20.0),
    ]
    assert check_units(records) == []


def test_class_conflict_flagged_once_per_element():
    records = [
        rec("LUCAS", "Cu", "aqua regia", 11.3, 7.9, 18.3),
        rec("RMQS", "Cu", "HF total", 13.9, 8.8, 22.1),
    ]
    findings = check_classes(records)
    assert len(findings) == 1
    assert "pseudo-total" in findings[0].detail and "total" in findings[0].detail


def test_unclassified_method_is_a_medium_finding():
    records = [
        rec("RMQS", "Cd", "method code 66_1", 0.10, 0.07, 0.17),
        rec("LUCAS", "Cd", "aqua regia", 0.21, 0.17, 0.44),
    ]
    findings = check_classes(records)
    assert any(f.severity == "medium" and "unclassified" in f.detail for f in findings)


def test_known_class_without_named_reagent_is_flagged():
    records = [rec("RMQS", "Cd (extractable)", "extractable, method code 66_1", 0.10, 0.07, 0.17)]
    findings = check_named_reagents(records)
    assert len(findings) == 1
    assert findings[0].severity == "medium" and "not the procedure" in findings[0].detail


def test_range_overlap_flags_disjoint_cohorts():
    records = [
        rec("LUCAS", "Pb", "aqua regia", 13.2, 11.5, 16.7),
        rec("UKCS", "Pb", "aqua regia", 35.4, 24.0, 55.0),
    ]
    findings = check_ranges(records)
    assert any("overlap 0.00" in f.detail for f in findings)


def test_range_overlap_silent_when_ranges_agree():
    records = [
        rec("A", "Zn", "aqua regia", 36.0, 26.0, 52.0),
        rec("B", "Zn", "aqua regia", 40.0, 30.0, 55.0),
    ]
    assert check_ranges(records) == []


def test_poolable_groups_separate_classes():
    records = [
        rec("LUCAS", "Cu", "aqua regia", 11.0, 8.0, 18.0),
        rec("UKCS", "Cu", "aqua regia", 14.0, 9.0, 22.0),
        rec("RMQS", "Cu", "HF total", 14.0, 9.0, 22.0),
    ]
    groups = poolable_groups(records)
    assert groups["Cu"]["pseudo-total"] == ["LUCAS", "UKCS"]
    assert groups["Cu"]["total"] == ["RMQS"]


def test_report_contains_findings_and_grouping():
    records = [
        rec("LUCAS", "Cd", "aqua regia", 0.21, 0.17, 0.44),
        rec("RMQS", "Cd", "HF total", 0.20, 0.12, 0.35),
    ]
    text = comparability_report(records)
    assert "Exposure comparability" in text
    assert "Poolable cohorts" in text
    assert "method class" in text
