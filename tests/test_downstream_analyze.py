"""Downstream analysis: the metrics, the layout tolerance, and the CLI wiring."""

from __future__ import annotations

import json

import numpy as np
import pytest
from click.testing import CliRunner

from ampliconflow.cli import main
from ampliconflow.downstream import (
    alpha_counts,
    analysis_for,
    analyze_path,
    bray_curtis,
    composition,
    faith_pd,
    load_table,
    matrix,
    parse_newick,
    pcoa,
    phylogenetic,
    rarefaction,
)
from ampliconflow.table import Feature, FeatureTable


def table() -> FeatureTable:
    features = [Feature(id=f"ASV_{i}", sequence="") for i in range(1, 6)]
    counts = {
        "S1": {"ASV_1": 10, "ASV_2": 5, "ASV_3": 1},
        "S2": {"ASV_1": 2, "ASV_4": 20},
        "S3": {"ASV_5": 7},
    }
    taxonomy = {
        "ASV_1": "d:Bacteria,p:Pseudomonadota",
        "ASV_2": "d:Bacteria,p:Pseudomonadota",
        "ASV_3": "d:Bacteria,p:Actinomycetota",
        "ASV_4": "d:Bacteria,p:Actinomycetota",
        "ASV_5": "d:Bacteria,p:Bacteroidota",
    }
    return FeatureTable(features=features, samples=sorted(counts), counts=counts, taxonomy=taxonomy)


def test_alpha_counts_matches_the_formulas() -> None:
    row = np.array([10, 5, 1, 0, 0])
    got = alpha_counts(row)
    p = np.array([10, 5, 1]) / 16
    assert got["reads"] == 16
    assert got["observed"] == 3
    assert got["shannon"] == pytest.approx(float(-(p * np.log(p)).sum()), abs=1e-4)
    assert got["simpson"] == pytest.approx(1 - float((p**2).sum()), abs=1e-4)
    assert got["evenness"] == pytest.approx(got["shannon"] / np.log(3), abs=1e-4)
    assert got["chao1"] >= 3


def test_alpha_counts_empty_sample_is_zero_not_an_error() -> None:
    got = alpha_counts(np.zeros(4, dtype=int))
    assert got["reads"] == 0 and got["observed"] == 0 and got["evenness"] is None


def test_rarefaction_is_non_decreasing_and_skips_depths_beyond_the_data() -> None:
    counts = np.array([[100, 50, 10, 0], [4, 4, 0, 0]], dtype=np.int64)
    curve = rarefaction(counts, depths=(2, 8, 40, 500), draws=8)
    assert set(curve) == {2, 8, 40}
    means = [curve[depth]["mean"] for depth in sorted(curve)]
    assert means == sorted(means)
    assert curve[40]["samples"] == 1


def test_bray_curtis_is_symmetric_with_a_zero_diagonal() -> None:
    counts, _, _ = analysis_matrix()
    d = bray_curtis(counts)
    assert np.allclose(d, d.T)
    assert np.allclose(np.diag(d), 0.0)
    assert d[0, 2] == pytest.approx(1.0)


def analysis_matrix() -> tuple[np.ndarray, list[str], list[str]]:
    from ampliconflow.downstream import matrix

    return matrix(table())


def test_pcoa_returns_coordinates_and_explained_variance() -> None:
    counts, samples, _ = analysis_matrix()
    coords, explained = pcoa(bray_curtis(counts))
    assert coords.shape[0] == len(samples)
    assert coords.shape[1] >= 1
    assert 0.0 < explained[0] <= 1.0
    assert sum(explained) <= 1.0001


def test_composition_keeps_the_unclassified_share() -> None:
    counts, _, _ = analysis_matrix()
    out = composition(table(), counts)
    assert out["rank"] == "phylum"
    assert out["top"][0]["name"] == "Actinomycetota"  # 1 + 20 reads beats 10 + 2 + 5
    assert sum(item["share"] for item in out["top"]) <= 1.001  # shares are rounded to 4dp
    assert out["distinct"] == 3


def test_analysis_for_produces_a_full_report() -> None:
    report = analysis_for(table()).report
    for key in ("per_sample", "rarefaction", "ordination", "composition", "richness"):
        assert key in report
    assert report["samples"] == 3
    assert report["ordination"]["distance"] == "bray-curtis"


def test_cli_analyze_writes_the_report(tmp_path) -> None:
    source = tmp_path / "counts.tsv"
    source.write_text(
        "feature_id\tsequence\ttaxonomy\tS1\tS2\n"
        "ASV_1\tACGT\td:Bacteria,p:Pseudomonadota\t10\t2\n"
        "ASV_2\tACGA\td:Bacteria,p:Actinomycetota\t5\t20\n"
    )
    out = tmp_path / "report"
    result = CliRunner().invoke(main, ["analyze", str(source), "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert "analysed" in result.output
    payload = json.loads((out / "analysis.json").read_text())
    assert payload["samples"] == 2
    assert (out / "alpha_diversity.tsv").exists()
    assert (out / "rarefaction.svg").exists()


def test_load_table_reads_the_released_sparse_layout(tmp_path) -> None:
    pyarrow = pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq

    release = tmp_path / "PRJX"
    (release / "tables").mkdir(parents=True)
    pq.write_table(
        pyarrow.table(
            {
                "feature_id": ["ASV_1", "ASV_2"],
                "domain": ["Bacteria", "Bacteria"],
                "phylum": ["Pseudomonadota", "Actinomycetota"],
            }
        ),
        release / "features.parquet",
    )
    pq.write_table(pyarrow.table({"sample_accession": ["S1", "S2"]}), release / "samples.parquet")
    pq.write_table(
        pyarrow.table({"sample_index": [0, 0, 1], "feature_index": [0, 1, 0], "count": [7, 3, 9]}),
        release / "tables" / "PRJX.parquet",
    )
    table = load_table(release / "tables" / "PRJX.parquet")
    assert table.samples == ["S1", "S2"]
    assert table.count("S1", "ASV_2") == 3
    assert "p:Pseudomonadota" in table.taxonomy["ASV_1"]


def test_parse_newick_and_faith_pd() -> None:
    tree = parse_newick("((A:1,B:1):1,(C:1,D:1):1);")
    assert faith_pd(tree, {"A", "B"}) == 3.0
    assert faith_pd(tree, {"A", "B", "C"}) == 5.0
    assert faith_pd(tree, {"A", "B", "C", "D"}) == 6.0
    assert faith_pd(tree, set()) == 0.0


def test_phylogenetic_says_why_it_cannot_run_without_a_tree() -> None:
    counts, _, _ = matrix(table())
    out = phylogenetic(table(), counts, None)
    assert out["available"] is False
    assert "tree stage" in out["reason"]


def test_beta_distance_is_reported_and_written(tmp_path) -> None:
    report = analysis_for(table()).report
    beta = report["beta_distance"]
    assert beta["metric"] == "bray-curtis"
    assert len(beta["matrix"]) == len(beta["samples"])
    assert beta["matrix"][0][0] == pytest.approx(0.0)

    source = tmp_path / "counts.tsv"
    source.write_text(
        "feature_id\tsequence\ttaxonomy\tS1\tS2\n"
        "ASV_1\tACGT\td:Bacteria,p:Pseudomonadota\t10\t2\n"
        "ASV_2\tACGA\td:Bacteria,p:Actinomycetota\t5\t20\n"
    )
    out = tmp_path / "report"
    analyze_path(source, out)
    assert (out / "beta_distance.tsv").exists()
    assert "sample\tS1\tS2" in (out / "beta_distance.tsv").read_text()


def test_faith_pd_is_written_when_a_tree_is_beside_the_table(tmp_path) -> None:
    source = tmp_path / "counts.tsv"
    source.write_text(
        "feature_id\tsequence\ttaxonomy\tS1\tS2\n"
        "ASV_1\tACGT\td:Bacteria,p:Pseudomonadota\t10\t2\n"
        "ASV_2\tACGA\td:Bacteria,p:Actinomycetota\t5\t20\n"
    )
    (tmp_path / "tree").mkdir()
    (tmp_path / "tree" / "tree.nwk").write_text("((ASV_1:1,ASV_2:1):1,ASV_3:1);")
    out = tmp_path / "report"
    report, written = analyze_path(source, out)
    assert report["phylogenetic"]["available"] is True
    assert written["faith_pd"].exists()
    assert report["phylogenetic"]["median"] is not None


def test_figures_carry_axes_and_a_band(tmp_path) -> None:
    source = tmp_path / "counts.tsv"
    source.write_text(
        "feature_id\tsequence\ttaxonomy\tS1\tS2\tS3\n"
        "ASV_1\tACGT\td:Bacteria,p:Pseudomonadota\t8000\t2\t9\n"
        "ASV_2\tACGA\td:Bacteria,p:Actinomycetota\t5000\t20\t1\n"
        "ASV_3\tACGG\td:Bacteria,p:Bacteroidota\t1\t9000\t4\n"
    )
    out = tmp_path / "report"
    written = analyze_path(source, out) if False else analyze_path(source, out)[1]
    rarefaction_svg = written["rarefaction_svg"].read_text()
    assert "reads per sample" in rarefaction_svg
    assert "polygon" in rarefaction_svg or "polyline" in rarefaction_svg
    ordination = written["ordination_svg"].read_text()
    assert "pcoa" in ordination and "circle" in ordination
    assert "alpha_shannon_svg" in written


def test_a_measurement_gains_a_banded_copy() -> None:
    """A metal concentration must be usable as a factor, or no grouped test can run."""
    import pandas as pd

    from ampliconflow.downstream.registry import derive_group_columns

    samples = pd.DataFrame(
        {
            "sample_accession": [f"S{i}" for i in range(6)],
            "Pb": [1.0, 2.0, 3.0, 10.0, 11.0, 12.0],
            "constant": [5.0] * 6,
        }
    )

    added = derive_group_columns(samples)

    assert "Pb_group" in added
    assert samples["Pb_group"].tolist() == ["low", "low", "low", "high", "high", "high"]
    assert samples["Pb"].tolist()[0] == 1.0  # the measurement is untouched
    assert "constant_group" not in samples.columns


def test_a_numeric_column_is_tested_as_a_covariate() -> None:
    """Six metal values are six levels of one sample; the covariate fit is the way in."""
    import numpy as np
    import pandas as pd

    from ampliconflow.downstream.registry import Context, permanova_effects

    n, f = 10, 8
    rng = np.random.default_rng(3)
    counts = rng.poisson(20, size=(n, f)).astype(float)
    counts[:, 0] += np.arange(n) * 5  # a feature that tracks x
    samples = pd.DataFrame({"sample_accession": [f"S{i}" for i in range(n)],
                            "Pb": np.arange(n, dtype=float)})
    context = Context(release=None, samples=samples, counts=counts,
                      features=[f"f{i}" for i in range(f)], taxonomy={})

    result = permanova_effects(context, permutations=49)

    rows = [row for row in result["rows"] if row.get("type") == "continuous"]
    assert rows and rows[0]["factor"] == "Pb"
    assert rows[0]["metrics"]["aitchison"]["r2"] > 0.1


def test_a_three_sample_level_runs_with_a_warning() -> None:
    """Three per level can carry a centroid; the result must say it is unstable."""
    import numpy as np
    import pandas as pd

    from ampliconflow.downstream.registry import Context, permanova_effects

    n, f = 6, 10
    rng = np.random.default_rng(5)
    counts = rng.poisson(20, size=(n, f)).astype(float)
    counts[3:, 0] += 40  # two clear blocks
    samples = pd.DataFrame(
        {"sample_accession": [f"S{i}" for i in range(n)],
         "group": ["a", "a", "a", "b", "b", "b"]}
    )
    context = Context(release=None, samples=samples, counts=counts,
                      features=[f"f{i}" for i in range(f)], taxonomy={})

    rows = permanova_effects(context, permutations=49)["rows"]

    factor = [row for row in rows if row.get("type") == "factor"]
    assert factor and factor[0]["factor"] == "group"
    assert factor[0]["smallest_level"] == 3
    assert "unstable" in factor[0]["warning"]
