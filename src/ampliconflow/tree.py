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
# mafft prints "v7.526 (2024/Oct/30)" with no program name, FastTree prints "FastTree Version
# 2.1.11". The reported version should not be "?" because the tool is shy about naming itself.
VERSION_RE = re.compile(
    r"(?:mafft\s+v?|FastTree(?: Version)?\s+|^\s*v)([0-9][\d.]*)", re.IGNORECASE | re.MULTILINE
)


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


def _usable(path: Path) -> bool:
    """Whether a stage's output is worth keeping: present and not empty.

    A run killed mid-stage leaves a zero-byte file behind. `exists()` called that done, so the
    next attempt skipped the aligner and handed an empty file to FastTree, which fails with
    "Cannot read .../features.aligned.fa" and reads like a fasttree problem when it is a stale
    artifact (Lawrencium, 2026-09-17). Empty is not a product of either stage.
    """
    try:
        return path.is_file() and path.stat().st_size > 0
    except OSError:
        return False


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
    if force or not _usable(alignment):
        code, out, err = run([aligner, "--auto", "--thread", str(threads), str(features_fa)])
        if code != 0 or not out.strip():
            raise EngineError(f"{ALIGNER} failed ({code}): {(err or out).strip()[:200]}")
        formats.write_text(alignment, out if out.endswith("\n") else out + "\n")
        if not _usable(alignment):
            raise EngineError(f"{ALIGNER} wrote no alignment to {alignment}")
    if force or not _usable(tree):
        code, out, err = run([builder, "-nt", "-quiet", str(alignment)])
        if code != 0 or not out.strip():
            raise EngineError(f"{BUILDER} failed ({code}): {(err or out).strip()[:200]}")
        formats.write_text(tree, out if out.endswith("\n") else out + "\n")
        if not _usable(tree):
            raise EngineError(f"{BUILDER} wrote no tree to {tree}")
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
    children: tuple[_Node, ...] = ()


def _read_label(body: str, position: int) -> tuple[str, int]:
    """Read a node label from `position`, quoted or bare, and return it with the new position."""
    length = len(body)
    while position < length and body[position].isspace():
        position += 1
    if position < length and body[position] == "'":
        position += 1
        start = position
        while position < length and body[position] != "'":
            position += 1
        label = body[start:position]
        return label, min(position + 1, length)
    start = position
    while position < length and body[position] not in ",():;":
        position += 1
    return body[start:position].strip(), position


def _read_length(body: str, position: int) -> tuple[float, int]:
    """Read an optional `:length` from `position`, defaulting to zero."""
    length = len(body)
    while position < length and body[position].isspace():
        position += 1
    if position >= length or body[position] != ":":
        return 0.0, position
    position += 1
    start = position
    while position < length and body[position] not in ",()":
        position += 1
    try:
        return float(body[start:position].strip() or 0.0), position
    except ValueError as error:
        raise ValueError(f"bad branch length: {body[start:position]!r}") from error


def parse_newick(text: str) -> _Node:
    """Parse a Newick tree into nodes. Raises ValueError on anything it cannot read.

    Iterative, not recursive. FastTree writes unbalanced trees, and one long backbone makes a
    caterpillar whose depth is the number of tips: the recursive version raised RecursionError
    at about a thousand tips (measured), which would fail a study's release after its denoise
    had already run.
    """
    body = text.strip()
    if body.endswith(";"):
        body = body[:-1]
    position = 0
    limit = len(body)
    children: list[_Node] = []
    stack: list[list[_Node]] = []
    while position < limit:
        character = body[position]
        if character.isspace() or character == ",":
            position += 1
            continue
        if character == "(":
            stack.append(children)
            children = []
            position += 1
            continue
        if character == ")":
            position += 1
            label, position = _read_label(body, position)
            length, position = _read_length(body, position)
            if not stack:
                raise ValueError("unbalanced parentheses in tree")
            closed = tuple(children)
            children = stack.pop()
            children.append(_Node(name=label, length=length, children=closed))
            continue
        label, position = _read_label(body, position)
        length, position = _read_length(body, position)
        if label or length:
            children.append(_Node(name=label, length=length))
    if stack:
        raise ValueError("unbalanced parentheses in tree")
    if len(children) != 1:
        raise ValueError(f"expected one root, found {len(children)}")
    root = children[0]
    if root.name == "" and root.length == 0.0 and not root.children:
        raise ValueError("empty tree")
    return root


def _edges_to_root(root: _Node) -> dict[str, tuple[tuple[str, float], ...]]:
    """For every tip, the edges from the root down to it, as (edge key, length) pairs.

    Each edge is keyed by the node below it, so two tips that share a branch share its key and
    the union over a sample counts that branch once. Iterative, for the same reason the parser
    is: a deep tree is a real tree.
    """
    paths: dict[str, tuple[tuple[str, float], ...]] = {}
    pending: list[tuple[_Node, tuple[tuple[str, float], ...], str]] = [(root, (), "root")]
    while pending:
        node, path, key = pending.pop()
        here = path if node is root else (*path, (key, float(node.length)))
        if node.children:
            for index, child in enumerate(node.children):
                pending.append((child, here, child.name or f"{key}/{index}"))
        else:
            paths[key] = here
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
    pending = [root]
    while pending:
        node = pending.pop()
        if node is not root:
            total += float(node.length)
        pending.extend(node.children)
    return round(total, 6)
