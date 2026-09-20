"""`ampflow tree`: build the tree for a run directory that does not have one.

The tree is an annex, so this command exists to add it to a study later: the table and the
counts already stand, and the run directory the batch worker keeps is enough to rebuild the
alignment and the tree without redoing the denoise and the taxonomy.
"""

from __future__ import annotations

from pathlib import Path

from click.testing import CliRunner

from ampliconflow.cli import main


class _Result:
    def __init__(self, run: Path) -> None:
        self.alignment = str(run / "tree" / "features.aligned.fa")
        self.tree = str(run / "tree" / "tree.nwk")

    def as_dict(self) -> dict:
        return {
            "alignment": self.alignment,
            "tree": self.tree,
            "method": "mafft --auto + fasttree -nt",
        }


def test_tree_builds_into_the_run_directory(tmp_path: Path, monkeypatch) -> None:
    run = tmp_path / "run"
    (run / "cluster").mkdir(parents=True)
    (run / "cluster" / "features.fa").write_text(">f1\nACGT\n>f2\nACGA\n")
    seen: dict[str, Path] = {}

    def fake(features_fa, out_dir, **kwargs):
        seen["features_fa"] = Path(features_fa)
        seen["out_dir"] = Path(out_dir)
        return _Result(run)

    monkeypatch.setattr("ampliconflow.tree.build_tree", fake)
    result = CliRunner().invoke(main, ["tree", str(run), "--threads", "3"])

    assert result.exit_code == 0, result.output
    assert seen["features_fa"].name == "features.fa"
    assert seen["out_dir"] == run / "tree"
    assert "tree" in result.output


def test_tree_without_a_feature_fasta_says_so(tmp_path: Path) -> None:
    run = tmp_path / "run"
    run.mkdir()

    result = CliRunner().invoke(main, ["tree", str(run)])

    assert result.exit_code != 0
    assert "no feature FASTA" in result.output
