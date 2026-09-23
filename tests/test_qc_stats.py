"""The QC statistics written into the sample metadata."""

from types import SimpleNamespace

from ampliconflow.qc.stats import QC_STAT_COLUMNS, qc_stats_from


def test_every_column_is_present_and_missing_values_stay_missing():
    stats = qc_stats_from({})
    assert set(stats) == set(QC_STAT_COLUMNS)
    assert stats["qc_length_median"] is None
    assert stats["qc_region"] is None


def test_reads_and_contamination_are_copied():
    report = {
        "reads": {
            "reads_examined": 1234,
            "length_median": 253.0,
            "length_min": 200,
            "length_max": 300,
            "n_rate": 0.001,
            "q30_rate": 0.93,
            "mean_quality": 35.5,
        },
        "identity": {"call": "16S", "method": "signature", "rate": 0.97},
        "primer_state": "present",
        "contamination": {"PhiX": 0.002, "adapter": 0.03},
        "poly_g_rate": 0.01,
    }
    verdict = SimpleNamespace(subfragment="V4", subfragment_confidence=0.9)
    stats = qc_stats_from(report, verdict)
    assert stats["qc_reads_examined"] == 1234
    assert stats["qc_length_median"] == 253.0
    assert stats["qc_identity_call"] == "16S"
    assert stats["qc_primer_state"] == "present"
    assert stats["qc_phix_rate"] == 0.002
    assert stats["qc_adapter_worst_rate"] == 0.03
    assert stats["qc_poly_g_rate"] == 0.01
    assert stats["qc_region"] == "V4"
    assert stats["qc_region_confidence"] == 0.9
