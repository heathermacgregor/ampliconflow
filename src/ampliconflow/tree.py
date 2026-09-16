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
