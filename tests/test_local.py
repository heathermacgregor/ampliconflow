

def test_a_stage_suffix_is_not_part_of_the_sample_name() -> None:
    """Feeding trimmed reads back in produced samples named `SRR1.trimmed`."""
    from ampliconflow.sources.local import _run_stem
    from pathlib import Path

    assert _run_stem(Path("SRR34420672.trimmed.fastq.gz")) == "SRR34420672"
    assert _run_stem(Path("SRR34420672_1.trimmed.fastq.gz")) == "SRR34420672_1"
    assert _run_stem(Path("SRR34420672_1.fastq.gz")) == "SRR34420672_1"
    assert _run_stem(Path("SRR34420672.merged.fastq")) == "SRR34420672"


def test_a_study_accession_is_read_from_a_suffixed_directory_name() -> None:
    """The release was published as `PRJNA1288356_trimmed` from the reads directory name."""
    from ampliconflow.sources.local import study_accession_from

    assert study_accession_from("PRJNA1288356_trimmed") == "PRJNA1288356"
    assert study_accession_from("PRJNA1288356") == "PRJNA1288356"
    assert study_accession_from("SRR34420672.trimmed") == "SRR34420672"
    assert study_accession_from("my_local_reads") == "my_local_reads"
