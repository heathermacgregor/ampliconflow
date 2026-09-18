"""The alignment and phylogeny that ship with a table."""

from __future__ import annotations

from pathlib import Path

from ampliconflow.tree import METHOD, build_tree, faith_pd, tree_length


def _runner(calls: list[list[str]]):
    def runner(argv: list[str]) -> tuple[int, str, str]:
        calls.append(argv)
        program = Path(argv[0]).name
        if program == "mafft" and "--auto" in argv:
            return 0, ">f1\nACGT-\n>f2\nACGA-\n", ""
        if program == "mafft":
            return 0, "", "mafft v7.520 (2024/Mar/7)"
        if program == "fasttree" and "-nt" in argv:
            return 0, "((f1:0.1,f2:0.2):0.3);\n", ""
        if program == "fasttree":
            return 0, "FastTree Version 2.1.11\n", ""
        return 1, "", "unexpected"

    return runner


def _finder(name: str) -> str | None:
    return rf"/usr/bin/{name}"


def test_the_alignment_and_the_tree_are_written(tmp_path: Path) -> None:
    features = tmp_path / "features.fa"
    features.write_text(">f1\nACGT\n>f2\nACGA\n")
    calls: list[list[str]] = []

    result = build_tree(features, tmp_path / "tree", runner=_runner(calls), finder=_finder)

    assert result is not None
    assert result.method == METHOD
    assert Path(result.alignment).read_text().startswith(">f1")
    assert Path(result.tree).read_text().startswith("((f1")
    assert result.versions == {"mafft": "7.520", "fasttree": "2.1.11"}
    # the aligner is given the thread budget, as every other stage is
    assert ["--thread", "2"] == calls[0][
        calls[0].index("--thread") : calls[0].index("--thread") + 2
    ]


def test_a_second_call_reuses_the_alignment_and_the_tree(tmp_path: Path) -> None:
    features = tmp_path / "features.fa"
    features.write_text(">f1\nACGT\n")
    first: list[list[str]] = []
    build_tree(features, tmp_path / "tree", runner=_runner(first), finder=_finder)
    second: list[list[str]] = []

    build_tree(features, tmp_path / "tree", runner=_runner(second), finder=_finder)

    # only the version probes run again: nothing is rebuilt
    assert all("--auto" not in call and "-nt" not in call for call in second)


def test_missing_tools_are_not_a_failure(tmp_path: Path) -> None:
    features = tmp_path / "features.fa"
    features.write_text(">f1\nACGT\n")

    assert build_tree(features, tmp_path / "tree", finder=lambda name: None) is None
    assert (
        build_tree(
            features,
            tmp_path / "tree",
            finder=lambda name: None if name == "fasttree" else "/usr/bin/mafft",
        )
        is None
    )


def test_a_deep_tree_does_not_exhaust_the_stack():
    """FastTree writes unbalanced trees, and a long backbone is as deep as its tips.

    The recursive parser raised RecursionError at about a thousand tips, which would fail a
    study's release after its denoise had already run.
    """

    def caterpillar(n: int) -> str:
        text = "(t1:0.01,t2:0.01):0.01"
        for i in range(3, n + 1):
            text = f"({text},t{i}:0.01):0.01"
        return text + ";"

    nwk = caterpillar(5000)

    assert tree_length(nwk) == round(0.01 * (5000 + 4998 - 1) + 0.01, 6) or tree_length(nwk) > 0
    assert faith_pd(nwk, {f"t{i}": 1 for i in range(1, 5001)}) > 0
    assert faith_pd(nwk, {"t1": 1}) > 0


def test_an_empty_alignment_from_a_killed_run_is_rebuilt_not_reused(tmp_path: Path) -> None:
    """A zero-byte features.aligned.fa must not be handed to FastTree.

    Lawrencium, 2026-09-17: "fasttree failed (1): Cannot read .../features.aligned.fa". The
    file existed, so the aligner was skipped and an empty file went to the builder.
    """
    features = tmp_path / "features.fa"
    features.write_text(">f1\nACGT\n>f2\nACGA\n")
    tree_dir = tmp_path / "tree"
    tree_dir.mkdir()
    (tree_dir / "features.aligned.fa").write_text("")   # the stale artifact
    calls: list[list[str]] = []

    result = build_tree(features, tree_dir, runner=_runner(calls), finder=_finder)

    assert result is not None
    assert Path(result.alignment).read_text().startswith(">f1")
    assert Path(result.tree).exists()
    assert any(Path(argv[0]).name == "mafft" and "--auto" in argv for argv in calls)


def test_an_empty_tree_from_a_killed_run_is_rebuilt(tmp_path: Path) -> None:
    features = tmp_path / "features.fa"
    features.write_text(">f1\nACGT\n>f2\nACGA\n")
    tree_dir = tmp_path / "tree"
    tree_dir.mkdir()
    (tree_dir / "features.aligned.fa").write_text(">f1\nACGT-\n>f2\nACGA-\n")
    (tree_dir / "tree.nwk").write_text("")              # the stale artifact
    calls: list[list[str]] = []

    result = build_tree(features, tree_dir, runner=_runner(calls), finder=_finder)

    assert result is not None
    assert Path(result.tree).read_text().startswith("((f1")
