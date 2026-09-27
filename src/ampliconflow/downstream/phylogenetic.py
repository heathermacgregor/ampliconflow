"""Phylogenetic diversity from a Newick tree: Faith's PD, UniFrac, and tree handling.

Kept from the legacy `diversity/phylogenetic.py`, which offered `load_tree`, `calculate_faith_pd`,
`calculate_unifrac`, `prune_tree_to_features`, `build_tree_fasttree`, `insert_sequences_sepp` and
`plot_tree` on top of scikit-bio.

What is carried over is the arithmetic that a reader will quote: the PD of a sample, unweighted and
weighted UniFrac between two samples, and pruning a tree to the observed features. FastTree and SEPP
are external tools, detected rather than vendored, exactly as the legacy treated them (and as the
pipeline already treats vsearch). Phylogenetic entropy is not carried: the legacy delegated it to
scikit-bio, and reproducing it without pinning the formula against that implementation is how a
column ends up quietly wrong, so it is marked pending in the ledger instead.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np


def read_newick(text: str) -> dict:
    """Parse Newick into nested dicts of name, length and children."""

    def parse_node(state: dict) -> dict:
        node: dict[str, Any] = {"name": "", "length": 0.0, "children": []}
        if state["i"] < state["n"] and text[state["i"]] == "(":
            state["i"] += 1
            while True:
                node["children"].append(parse_node(state))
                if text[state["i"]] == ",":
                    state["i"] += 1
                    continue
                if text[state["i"]] == ")":
                    state["i"] += 1
                    break
        start = state["i"]
        while state["i"] < state["n"] and text[state["i"]] not in ",():;":
            state["i"] += 1
        node["name"] = text[start : state["i"]].strip()
        if state["i"] < state["n"] and text[state["i"]] == ":":
            state["i"] += 1
            start = state["i"]
            while state["i"] < state["n"] and text[state["i"]] not in ",():;":
                state["i"] += 1
            try:
                node["length"] = float(text[start : state["i"]])
            except ValueError:
                node["length"] = 0.0
        return node

    cleaned = " ".join(text.split()).rstrip(";")
    return parse_node({"i": 0, "n": len(cleaned)})


def load_tree(path: str | Path) -> dict:
    """Read a Newick file into the nested-dict form used here."""
    return read_newick(Path(path).read_text(encoding="utf-8"))


def tree_tips(node: dict) -> set[str]:
    """Every tip below a node."""
    if not node["children"]:
        return {node["name"]} if node["name"] else set()
    tips: set[str] = set()
    for child in node["children"]:
        tips |= tree_tips(child)
    return tips


def prune_to_tips(node: dict, keep: set[str], *, is_root: bool = True) -> dict | None:
    """The tree restricted to `keep`, dropping branches that lead only to absent tips.

    The root is never collapsed: a community with one observed feature still has a stem, and
    losing it would make its phylogenetic diversity zero.
    """
    if not node["children"]:
        return dict(node) if node["name"] in keep else None
    children = [
        pruned
        for child in node["children"]
        if (pruned := prune_to_tips(child, keep, is_root=False)) is not None
    ]
    if not children:
        return None
    if len(children) == 1 and not is_root and not node["name"]:
        # an unlabelled internal node with one surviving child folds into that child
        merged = dict(children[0])
        merged["length"] = float(merged.get("length", 0.0)) + float(node["length"])
        return merged
    pruned = dict(node)
    pruned["children"] = children
    return pruned


def _clades(
    node: dict, prefix: tuple[int, ...] = ()
) -> list[tuple[tuple[int, ...], float, set[str]]]:
    """Every branch as (path key, length, tips below it), root last."""
    out: list[tuple[tuple[int, ...], float, set[str]]] = []
    for index, child in enumerate(node["children"]):
        key = prefix + (index,)
        out.append((key, float(child["length"]), tree_tips(child)))
        out.extend(_clades(child, key))
    return out


def faith_pd(tree: dict, observed: set[str]) -> float:
    """Faith's phylogenetic diversity: the branch length of the subtree spanning the tips."""
    return round(sum(length for _, length, tips in _clades(tree) if tips & observed), 5)


def unifrac_unweighted(
    tree: dict, first: dict[str, float], second: dict[str, float]
) -> dict[str, Any]:
    """Fraction of branch length not shared between two communities, presence only."""
    present = {tip for tip, value in first.items() if value > 0} | {
        tip for tip, value in second.items() if value > 0
    }
    if not present:
        return {"available": False, "reason": "neither community has an observed feature"}
    pruned = prune_to_tips(tree, present)
    if pruned is None:
        return {"available": False, "reason": "no branch of the tree reaches the observed features"}
    in_first = {tip for tip, value in first.items() if value > 0}
    in_second = {tip for tip, value in second.items() if value > 0}
    shared = 0.0
    unshared = 0.0
    for _, length, tips in _clades(pruned):
        only_first = bool(tips & in_first) and not (tips & in_second)
        only_second = bool(tips & in_second) and not (tips & in_first)
        if only_first or only_second:
            unshared += length
        else:
            shared += length
    total = shared + unshared
    return {
        "available": True,
        "metric": "unweighted_unifrac",
        "distance": round(unshared / total, 5) if total else None,
        "shared_length": round(shared, 5),
        "unshared_length": round(unshared, 5),
    }


def unifrac_weighted(
    tree: dict, first: dict[str, float], second: dict[str, float]
) -> dict[str, Any]:
    """Lozupone's weighted UniFrac: branch lengths weighted by the abundance difference."""
    total_first = float(sum(value for value in first.values() if value > 0))
    total_second = float(sum(value for value in second.values() if value > 0))
    if total_first <= 0 or total_second <= 0:
        return {"available": False, "reason": "both communities need a positive total abundance"}
    present = {tip for tip, value in first.items() if value > 0} | {
        tip for tip, value in second.items() if value > 0
    }
    pruned = prune_to_tips(tree, present)
    if pruned is None:
        return {"available": False, "reason": "no branch of the tree reaches the observed features"}
    numerator = 0.0
    denominator = 0.0
    for _, length, tips in _clades(pruned):
        p_first = sum(first.get(tip, 0.0) for tip in tips) / total_first
        p_second = sum(second.get(tip, 0.0) for tip in tips) / total_second
        numerator += length * abs(p_first - p_second)
        denominator += length * (p_first + p_second)
    return {
        "available": True,
        "metric": "weighted_unifrac",
        "distance": round(numerator / denominator, 5) if denominator else None,
    }


def phylo_covariance(tree: dict, tips: list[str]) -> np.ndarray:
    """The phylogenetic covariance: shared branch length from the root to each pair's ancestor."""
    paths: dict[str, list[tuple[tuple[int, ...], float]]] = {}

    def walk(node: dict, key: tuple[int, ...], path: list[tuple[tuple[int, ...], float]]) -> None:
        here = path + [(key, float(node["length"]))]
        if not node["children"]:
            if node["name"]:
                paths[node["name"]] = here[1:]
            return
        for index, child in enumerate(node["children"]):
            walk(child, key + (index,), here)

    walk(tree, (), [])
    size = len(tips)
    covariance = np.zeros((size, size))
    for i, first in enumerate(tips):
        left = dict(paths.get(first, []))
        for j, second in enumerate(tips):
            shared = 0.0
            for key, length in paths.get(second, []):
                if key in left:
                    shared += min(length, left[key])
            covariance[i, j] = shared
    return covariance
