

def test_a_stage_suffix_is_not_part_of_the_sample_name() -> None:
    """Feeding trimmed reads back in produced samples named `SRR1.trimmed`."""
    from ampliconflow.sources.local import _run_stem
    from pathlib import Path

    assert _run_stem(Path("SRR34420672.trimmed.fastq.gz")) == "SRR34420672"
    assert _run_stem(Path("SRR34420672_1.trimmed.fastq.gz")) == "SRR34420672_1"
    assert _run_stem(Path("SRR34420672_1.fastq.gz")) == "SRR34420672_1"
    assert _run_stem(Path("SRR34420672.merged.fastq")) == "SRR34420672"
