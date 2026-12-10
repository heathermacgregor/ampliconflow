"""Choosing DADA2's filter parameters from the reads."""

from ampliconflow.qc import filters
from ampliconflow.qc.reads import Q30, read_stats


def _stats(profile: tuple[float, ...], **over):
    base = dict(
        path="reads.fastq.gz",
        reads_examined=1000,
        length_min=250,
        length_p10=250.0,
        length_median=253.0,
        length_mean=253.0,
        length_p90=253.0,
        length_max=253,
        gc_rate=0.5,
        n_rate=0.0,
        mean_quality=30.0,
        q30_rate=0.9,
        quality_profile=profile,
    )
    base.update(over)
    from ampliconflow.qc.reads import ReadStats

    return ReadStats(**base)


def test_a_quality_drop_shortens_the_read():
    """Quality high for 200 positions, then falling away: truncate near the drop."""
    profile = tuple([36.0] * 200 + [10.0] * 53)

    choice = filters.choose_filter(_stats(profile))

    assert 100 <= choice.trunc_len <= 205
    assert choice.evidence["crossing"] is not None
    assert "drops below" in choice.reason
    # the legacy constants travel with every choice
    assert (choice.max_ee, choice.trunc_q, choice.min_len) == (2.0, 2, 20)


def test_a_good_run_is_kept_whole_up_to_its_shortest_read():
    choice = filters.choose_filter(_stats(tuple([36.0] * 300)))

    assert choice.trunc_len == 250  # never longer than the shortest read in the file
    assert choice.evidence["capped_by"] == "capped by the shortest read in the file"
    assert "quality stays at or above" in choice.reason


def test_no_quality_scores_is_not_guessed_at():
    choice = filters.choose_filter(_stats(()))

    assert choice.trunc_len == 0
    assert "no quality scores" in choice.reason


def test_a_run_that_is_bad_from_the_start_stops_at_the_floor():
    choice = filters.choose_filter(_stats(tuple([8.0] * 250)))

    assert choice.trunc_len == filters.DEFAULT_MIN_TRUNC_LEN
    assert "floor" in choice.reason


def test_one_noisy_position_does_not_set_the_length():
    """A single bad position is averaged away by the smoothing window."""
    profile = tuple([36.0] * 220 + [5.0] + [36.0] * 32)

    choice = filters.choose_filter(_stats(profile))

    assert choice.trunc_len > 200


def test_the_profile_and_the_histogram_come_out_of_one_pass(tmp_path):
    import gzip

    path = tmp_path / "reads.fastq.gz"
    with gzip.open(path, "wt") as handle:
        for index in range(10):
            sequence = "ACGT" * 25 if index % 2 else "ACGT" * 20
            quality = "".join(chr(Q30 + 33) for _ in sequence)
            handle.write(f"@r{index}\n{sequence}\n+\n{quality}\n")

    stats = read_stats(path, max_reads=100)

    assert len(stats.quality_profile) == 100
    assert stats.quality_profile[0] == Q30
    assert len(stats.length_histogram) == 2  # 80 and 100
    assert sum(count for _, count in stats.length_histogram) == 10


def test_truncation_never_passes_the_shortest_read():
    """DADA2 filters per file, and a truncation past the end of a read is a hard error there."""
    profile = tuple([36.0] * 300)

    choice = filters.choose_filter(_stats(profile, length_min=250, length_p10=250.0))

    assert choice.trunc_len == 250
    assert choice.evidence["capped_by"] == "capped by the shortest read in the file"


def test_reads_that_vary_below_the_floor_are_not_truncated():
    """Better no truncation than a length that cuts real sequence off the short reads."""
    profile = tuple([36.0] * 300)

    choice = filters.choose_filter(_stats(profile, length_min=40, length_p10=60.0))

    assert choice.trunc_len == 0
    assert "not truncated" in choice.reason
    assert choice.evidence["capped_by"].startswith("read lengths vary below")


def _choice(length: int) -> filters.FilterChoice:
    return filters.FilterChoice(length, 2.0, 2, 20, "chosen", {})


def test_one_table_gets_one_truncation_length():
    """Six per-run lengths must become one, or no ASV can be shared between samples."""
    lengths = {"a": 163, "b": 142, "c": 280, "d": 100}
    choices = {name: _choice(value) for name, value in lengths.items()}

    shared = filters.uniform_truncation(choices)

    assert {choice.trunc_len for choice in shared.values()} == {100}
    assert shared["a"].evidence["per_run_trunc_len"] == 163
    assert shared["a"].evidence["shared_set_by"] == "d"
    assert "shortest length the runs asked for" in shared["a"].reason


def test_a_run_with_no_truncation_takes_the_shared_length():
    choices = {"a": _choice(0), "b": _choice(180)}

    shared = filters.uniform_truncation(choices)

    assert shared["a"].trunc_len == 180
    assert shared["b"].trunc_len == 180


def test_a_table_where_nobody_truncates_keeps_no_truncation():
    choices = {"a": _choice(0), "b": _choice(0)}

    shared = filters.uniform_truncation(choices)

    assert {choice.trunc_len for choice in shared.values()} == {0}


def test_one_run_alone_keeps_its_own_length():
    shared = filters.uniform_truncation({"only": _choice(199)})

    assert shared["only"].trunc_len == 199


def test_agreeing_runs_take_the_shortest_length():
    choices = {name: _choice(value) for name, value in
               {"a": 163, "b": 160, "c": 170}.items()}

    shared, decision = filters.table_truncation(choices)

    assert {choice.trunc_len for choice in shared.values()} == {160}
    assert decision["method"] == "shared_minimum"
    assert decision["chosen_trunc_len"] == 160
    assert decision["alternatives"]["shared_median"] == 163


def test_a_wide_spread_leaves_the_table_untruncated():
    """The real case: six runs at 100 to 280 bases must not be cut to 100 for every sample."""
    lengths = {"a": 163, "b": 142, "c": 280, "d": 100}
    choices = {name: _choice(value) for name, value in lengths.items()}

    shared, decision = filters.table_truncation(choices)

    assert {choice.trunc_len for choice in shared.values()} == {0}
    assert decision["method"] == "no_truncation_variable_quality"
    assert decision["alternatives"]["shared_minimum"] == 100
    assert "would cost" in decision["alternatives"]["rejected"]
    assert shared["a"].evidence["per_run_trunc_len"] == 163


def test_the_threshold_is_recorded_with_the_decision():
    choices = {name: _choice(value) for name, value in {"a": 100, "b": 130}.items()}

    _, decision = filters.table_truncation(choices)

    assert decision["spread_share"] == 0.261
    assert decision["spread_threshold"] == filters.SPREAD_THRESHOLD
    assert decision["method"] == "no_truncation_variable_quality"
