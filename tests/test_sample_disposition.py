"""Sample-level disposition: drop bad samples, never split a study."""

from types import SimpleNamespace

from ampliconflow.qc.gate import (
    DROP,
    KEEP,
    Thresholds,
    disposition,
    evaluate,
    study_summary,
)
from ampliconflow.qc.identity import IdentityCall
from ampliconflow.qc.reads import ReadStats
from ampliconflow.qc.subfragment import expected_amplicon


def read_stats(reads=10_000, median=253.0):
    return ReadStats(
        path="r1.fastq.gz",
        reads_examined=reads,
        length_min=200,
        length_p10=240.0,
        length_median=median,
        length_mean=median,
        length_p90=260.0,
        length_max=300,
        gc_rate=0.52,
        n_rate=0.001,
        mean_quality=35.0,
        q30_rate=0.92,
    )


def identity(call="16S"):
    return IdentityCall(method="signature", call=call, rate=0.95, evidence=())


def gene_report(region="V4"):
    return SimpleNamespace(subfragment=region)


def result_for(region="V4", call="16S", reads=10_000, median=253.0, confidence=0.9):
    return evaluate(
        identity=identity(call),
        read_stats=read_stats(reads=reads, median=median),
        gene_report=gene_report(region),
        thresholds=Thresholds(),
        region_confidence=confidence,
    )


def test_clean_sample_is_kept():
    verdict, reason = disposition(result_for())
    assert verdict == KEEP
    assert reason == ""


def test_non_16s_sample_is_dropped():
    verdict, reason = disposition(result_for(call="not_16S"))
    assert verdict == DROP
    assert reason.startswith("16S identity")


def test_thin_sample_is_dropped():
    verdict, reason = disposition(result_for(reads=10))
    assert verdict == DROP
    assert reason.startswith("reads sampled")


def test_read_longer_than_its_own_fragment_is_dropped():
    _, high = expected_amplicon("V4")
    verdict, reason = disposition(result_for(median=high + 200))
    assert verdict == DROP
    assert reason.startswith("amplicon length")


def test_short_single_end_read_is_kept():
    low, _ = expected_amplicon("V4")
    verdict, _reason = disposition(result_for(median=low - 100))
    assert verdict == KEEP


def test_multi_region_study_is_not_split_only_pruned():
    # Same study, two method groups. One sample matches its own band, the other
    # overshoots its own band. The study survives with the good sample.
    _, v4_high = expected_amplicon("V4")
    _, v3_high = expected_amplicon("V3")
    good = disposition(result_for(region="V4", median=v4_high - 50, confidence=0.9))
    bad = disposition(result_for(region="V3", median=v3_high + 400, confidence=0.9))
    summary = study_summary([good, bad])
    assert summary["samples"] == 2
    assert summary["kept"] == 1
    assert summary["dropped"] == 1
    assert summary["study_blocked"] is False
    assert summary["dropped_by_check"] == {"amplicon length": 1}


def test_study_blocked_only_when_every_sample_is_dropped():
    summary = study_summary(
        [disposition(result_for(call="not_16S")), disposition(result_for(reads=1))]
    )
    assert summary["kept"] == 0
    assert summary["study_blocked"] is True


def test_ambiguous_region_label_cannot_drop_a_sample():
    # A study with two labels, or one that says "region unknown", must never lose a
    # sample for its length. The audit found 106 of 195 runs carry two or more labels.
    _, high = expected_amplicon("V4")
    two_labels = evaluate(
        identity=identity(),
        read_stats=read_stats(median=high + 300),
        gene_report=gene_report("V4"),
        region_labels=("V4", "V5-V6"),
    )
    assert disposition(two_labels)[0] == KEEP
    unknown = evaluate(
        identity=identity(),
        read_stats=read_stats(median=high + 300),
        gene_report=gene_report("V4"),
        region_labels=("region unknown",),
    )
    assert disposition(unknown)[0] == KEEP


def test_confident_region_label_still_drops_a_contradicted_sample():
    _, high = expected_amplicon("V4")
    result = evaluate(
        identity=identity(),
        read_stats=read_stats(median=high + 300),
        gene_report=gene_report("V4"),
        region_labels=("V4",),
    )
    assert disposition(result)[0] == DROP


def test_low_confidence_region_call_cannot_drop_a_sample():
    # A single label with a weak measured confidence is still a guess.
    _, high = expected_amplicon("V4")
    result = evaluate(
        identity=identity(),
        read_stats=read_stats(median=high + 300),
        gene_report=gene_report("V4"),
        region_labels=("V4",),
        region_confidence=0.2,
    )
    assert disposition(result)[0] == KEEP


def test_high_confidence_single_label_drops_a_contradicted_sample():
    _, high = expected_amplicon("V4")
    result = evaluate(
        identity=identity(),
        read_stats=read_stats(median=high + 300),
        gene_report=gene_report("V4"),
        region_labels=("V4",),
        region_confidence=0.95,
    )
    assert disposition(result)[0] == DROP
