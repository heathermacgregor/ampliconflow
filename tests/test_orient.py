"""Orientation normalisation: reverse-complement the reads that start at the reverse primer."""

from __future__ import annotations

import gzip

from ampliconflow.qc.orient import orient_file


def test_a_reverse_read_is_flipped_and_a_forward_read_is_left(tmp_path) -> None:
    source = tmp_path / "in.fastq.gz"
    forward = "CCTACGGGAGGCAGCAG" + "A" * 40
    reverse = "GGACTACAGGGTATCTAAT" + "C" * 40
    with gzip.open(source, "wt") as handle:
        handle.write(f"@fwd\n{forward}\n+\n{'I' * len(forward)}\n")
        handle.write(f"@rev\n{reverse}\n+\n{'I' * len(reverse)}\n")
    out = tmp_path / "out.fastq.gz"
    result = orient_file(source, out, forward_patterns=["CCTACGGG[AGCT]GGCAGCAG"],
                         reverse_patterns=["GGACTAC[ACGT]GGGTATCTAAT"])
    assert (result.reads, result.forward, result.flipped) == (2, 1, 1)
    text = gzip.open(out, "rt").read()
    assert "CCTACGGGAGGCAGCAG" in text  # forward read unchanged
    assert "ATTAGATACCCTGTAGTCC" in text  # reverse read complemented


def test_an_unoriented_read_is_counted_not_guessed(tmp_path) -> None:
    source = tmp_path / "in.fastq.gz"
    with gzip.open(source, "wt") as handle:
        handle.write(f"@x\n{'A' * 50}\n+\n{'I' * 50}\n")
    out = tmp_path / "out.fastq.gz"
    result = orient_file(source, out, forward_patterns=["CCTACGGG[AGCT]GGCAGCAG"],
                         reverse_patterns=["GGACTAC[ACGT]GGGTATCTAAT"])
    assert result.unoriented == 1
    assert result.flipped == 0


def test_a_sample_says_whether_any_flip_is_needed(tmp_path) -> None:
    from ampliconflow.qc.orient import reversed_share

    source = tmp_path / "in.fastq.gz"
    forward = "CCTACGGGAGGCAGCAG" + "A" * 40
    reverse = "GGACTACAGGGTATCTAAT" + "C" * 40
    with gzip.open(source, "wt") as handle:
        for index in range(20):
            body = reverse if index % 2 else forward
            handle.write(f"@r{index}\n{body}\n+\n{'I' * len(body)}\n")
    share = reversed_share(source, forward_patterns=["CCTACGGG[AGCT]GGCAGCAG"],
                           reverse_patterns=["GGACTAC[ACGT]GGGTATCTAAT"])
    assert 0.4 < share < 0.6
