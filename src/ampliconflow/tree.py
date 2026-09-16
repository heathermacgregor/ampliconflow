"""The alignment and phylogeny that belong with a feature table.

A feature table says which sequences are present and how often. It cannot say how related
they are, and every UniFrac-family or Faith's PD analysis needs that, so a consumer without a
tree has to align the ASVs and build one before any community comparison. Doing it here means
the release is complete for that purpose, and it is done once, by the same pipeline, with the
tools recorded.

MAFFT aligns (its default is the right trade-off at ASV counts: `--auto` picks an algorithm
from the input size) and FastTree builds the tree under a GTR+CAT model, which is the usual
choice for 16S trees at this scale. Both talk on standard output, so they run through the same
injected runner as every other engine and the tests never need them installed.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from os import PathLike
from pathlib import Path

from .engines import Runner, subprocess_runner, which
from .errors import EngineError
from .storage import formats

ALIGNER = "mafft"
BUILDER = "fasttree"
TREE_DIR = "tree"
ALIGNED_SUFFIX = "features.aligned.fa"
TREE_SUFFIX = "tree.nwk"
METHOD = "mafft --auto + fasttree -nt"
VERSION_RE = re.compile(r"(?:mafft\s+v?|FastTree(?: Version)?\s+)([\d.]+)", re.IGNORECASE)


@dataclass(frozen=True)
class TreeRun:
    """Where the alignment and the tree are, and what made them."""

    alignment: str
    tree: str
    aligner: str
    builder: str
    method: str = METHOD
    versions: dict[str, str | None] = field(default_factory=dict)

    def as_dict(self) -> dict[str, object]:
        return {
            "alignment": self.alignment,
            "tree": self.tree,
            "method": self.method,
            "aligner": self.aligner,
            "builder": self.builder,
            "versions": dict(self.versions),
        }


def _version(argv: list[str], runner: Runner) -> str | None:
    """The tool's version, from wherever it prints it (mafft uses stderr, fasttree stdout)."""
    code, out, err = runner(argv)
    match = VERSION_RE.search(f"{out}\n{err}")
    return match.group(1) if match else None


def build_tree(
    features_fa: str | PathLike[str],
    out_dir: str | PathLike[str],
    *,
    runner: Runner | None = None,
    finder=which,
    threads: int = 2,
    force: bool = False,
) -> TreeRun | None:
    """Align the features and build a tree. Returns None when the tools are not installed.

    None is not a failure: a run without mafft and fasttree still produces a table, and the
    caller records that the tree was skipped and why, rather than failing a study over it.
    """
    aligner = finder(ALIGNER)
    builder = finder(BUILDER)
    if not aligner or not builder:
        return None
    run = runner or subprocess_runner
    target = Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)
    alignment = target / ALIGNED_SUFFIX
    tree = target / TREE_SUFFIX
    if force or not alignment.exists():
        code, out, err = run([aligner, "--auto", "--thread", str(threads), str(features_fa)])
        if code != 0 or not out.strip():
            raise EngineError(f"{ALIGNER} failed ({code}): {(err or out).strip()[:200]}")
        formats.write_text(alignment, out if out.endswith("\n") else out + "\n")
    if force or not tree.exists():
        code, out, err = run([builder, "-nt", "-quiet", str(alignment)])
        if code != 0 or not out.strip():
            raise EngineError(f"{BUILDER} failed ({code}): {(err or out).strip()[:200]}")
        formats.write_text(tree, out if out.endswith("\n") else out + "\n")
    return TreeRun(
        alignment=str(alignment),
        tree=str(tree),
        aligner=str(aligner),
        builder=str(builder),
        versions={
            ALIGNER: _version([aligner, "--version"], run),
            BUILDER: _version([builder, "-help"], run),
        },
    )


# ---------------------------------------------------------------------------
# Faith's phylogenetic diversity: how much of the tree a sample's features span.
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class _Node:
    """One node of a parsed tree: its children and the length of the edge above it."""

    name: str
    length: float
    children: tuple["_Node", ...] = ()


def parse_newick(text: str) -> _Node:
    """Parse a Newick tree into nodes. Raises ValueError on anything it cannot read.

    A phylogeny is only usable for a diversity calculation if it parses, and a release should
    not carry a number computed from a tree that did not. No dependency is added for this:
    the grammar that matters here is small (subtree, comma, label, optional `:length`).
    """
    body = text.strip()
    if body.endswith(";"):
        body = body[:-1]
    position = 0

    def skip_space() -> None:
        nonlocal position
        while position < len(body) and body[position].isspace():
            position += 1

    def read_length() -> float:
        nonlocal position
        skip_space()
        if position >= len(body) or body[position] != ":":
            return 0.0
        position += 1
        start = position
        while position < len(body) and body[position] not in ",()":
            position += 1
        try:
            return float(body[start:position].strip() or 0.0)
        except ValueError as error:
            raise ValueError(f"bad branch length: {body[start:position]!r}") from error

    def read_label() -> str:
        nonlocal position
        skip_space()
        if position < len(body) and body[position] == "'":
            position += 1
            start = position
            while position < len(body) and body[position] != "'":
                position += 1
            label = body[start:position]
            position += 1
            return label
        start = position
        while position < len(body) and body[position] not in ",():;":
            position += 1
        return body[start:position].strip()

    def read_node() -> _Node:
        nonlocal position
        skip_space()
        if position < len(body) and body[position] == "(":
            position += 1
            children = [read_node()]
            skip_space()
            while position < len(body) and body[position] == ",":
                position += 1
                children.append(read_node())
                skip_space()
            if position >= len(body) or body[position] != ")":
                raise ValueError("unbalanced parentheses in tree")
            position += 1
            label = read_label()
            return _Node(name=label, length=read_length(), children=tuple(children))
        label = read_label()
        return _Node(name=label, length=read_length(), children=())

    root = read_node()
    skip_space()
    if position < len(body):
        raise ValueError(f"trailing text in tree at {position}")
    if not root.children and not root.name:
        raise ValueError("empty tree")
    return root


def _edges_to_root(root: _Node) -> dict[str, tuple[tuple[str, float], ...]]:
    """For every tip, the edges from the root down to it, as (edge key, length) pairs.

    Each edge is keyed by the node below it, so two tips that share a branch share its key and
    the union over a sample counts that branch once. (An earlier version keyed internal nodes
    by a counter, which gave one edge two keys and made Faith's PD exceed the whole tree.)
    """
    paths: dict[str, tuple[tuple[str, float], ...]] = {}

    def walk(node: _Node, path: tuple[tuple[str, float], ...], key: str) -> None:
        here = path if node is root else (*path, (key, float(node.length)))
        if node.children:
            for index, child in enumerate(node.children):
                walk(child, here, child.name or f"{key}/{index}")
        else:
            paths[key] = here

    walk(root, (), "root")
    return paths


def faith_pd(newick: str, features: Mapping[str, float]) -> float:
    """Faith's phylogenetic diversity for one sample: the branch length its features span.

    `features` maps a tip label (feature id) to a weight, and only the keys matter: whether a
    feature is present decides which branches the sample reaches. Tips the tree does not carry
    are ignored, because a feature that is in the table and not in the tree cannot be placed.
    """
    root = parse_newick(newick)
    paths = _edges_to_root(root)
    seen: dict[str, float] = {}
    for feature in features:
        for key, length in paths.get(feature, ()):
            seen[key] = length
    return round(sum(seen.values()), 6)


def tree_length(newick: str) -> float:
    """The total branch length of a tree, so PD can be read as a share of it."""
    root = parse_newick(newick)
    total = 0.0

    def walk(node: _Node) -> None:
        nonlocal total
        if node is not root:
            total += float(node.length)
        for child in node.children:
            walk(child)

    walk(root)
    return round(total, 6)
