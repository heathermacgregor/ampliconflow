"""The trimming figure: SVG, written without a plotting library."""

from ampliconflow.qc.figures import trimming_svg
from ampliconflow.qc.reads import ReadStats


def _stats(median: float, histogram: tuple[tuple[float, int], ...]) -> ReadStats:
    return ReadStats(
        path="reads.fastq.gz",
        reads_examined=sum(count for _, count in histogram),
        length_min=int(histogram[0][0]),
        length_p10=median,
        length_median=median,
        length_mean=median,
        length_p90=median,
        length_max=int(histogram[-1][0]),
        gc_rate=0.5,
        n_rate=0.0,
        mean_quality=32.0,
        q30_rate=0.9,
        length_histogram=histogram,
    )


def test_the_figure_is_svg_with_both_curves_and_the_length():
    before = _stats(290.0, ((250.0, 100), (290.0, 400), (301.0, 50)))
    after = _stats(253.0, ((200.0, 50), (253.0, 500)))

    svg = trimming_svg(before, after, title="ERR1", trunc_len=253)

    assert svg.startswith("<svg") and svg.rstrip().endswith("</svg>")
    assert svg.count("<path") == 2  # before and after
    assert "truncLen 253" in svg
    assert "before: 550 reads" in svg and "after: 550 reads" in svg


def test_a_run_with_no_histogram_still_writes_a_figure():
    empty = (
        _stats(0.0, ())
        if False
        else ReadStats(
            path="reads.fastq.gz",
            reads_examined=0,
            length_min=0,
            length_p10=0.0,
            length_median=0.0,
            length_mean=0.0,
            length_p90=0.0,
            length_max=0,
            gc_rate=0.0,
            n_rate=0.0,
            mean_quality=None,
            q30_rate=None,
        )
    )

    svg = trimming_svg(empty, empty, title="EMPTY")

    assert "<svg" in svg and "truncLen" not in svg
