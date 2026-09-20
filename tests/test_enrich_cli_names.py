"""Every name the enrich command calls must exist, which is what the last NameError was.

The command runs two post-processing steps on the artifact (bucket, then merge). Neither had a
test that executes the command, so a missing import reached the cluster (2026-09-19).
"""

from __future__ import annotations

import ast
import pathlib

CLI = pathlib.Path(__file__).resolve().parent.parent / "src" / "ampliconflow" / "cli.py"


def _called_names(node: ast.AST) -> set[str]:
    return {
        child.func.id
        for child in ast.walk(node)
        if isinstance(child, ast.Call) and isinstance(child.func, ast.Name)
    }


def test_the_enrich_command_imports_every_name_it_calls():
    """Names used at the artifact post-processing sites must be imported in that function."""
    tree = ast.parse(CLI.read_text())
    function = next(
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.FunctionDef) and node.name == "enrich_publications"
    )
    imported = {
        alias.asname or alias.name.split(".")[-1]
        for child in ast.walk(function)
        if isinstance(child, ast.ImportFrom)
        for alias in child.names
    } | {
        name
        for child in ast.walk(function)
        if isinstance(child, ast.Import)
        for alias in child.names
        for name in [alias.asname or alias.name.split(".")[-1]]
    }
    module_level = {
        alias.asname or alias.name.split(".")[-1]
        for child in tree.body
        if isinstance(child, ast.ImportFrom)
        for alias in child.names
    }
    called = _called_names(function)
    known_builtins = {
        "str",
        "len",
        "int",
        "float",
        "bool",
        "set",
        "dict",
        "list",
        "tuple",
        "sorted",
        "print",
        "range",
        "enumerate",
        "zip",
        "any",
        "all",
        "sum",
        "min",
        "max",
        "type",
        "isinstance",
        "getattr",
        "hasattr",
        "round",
        "open",
        "Path",
        "json",
        "time",
        "next",
        "iter",
    }
    undefined = {
        name
        for name in called
        if name not in imported
        and name not in module_level
        and name not in known_builtins
        and not name.startswith("_")
    }
    assert not undefined, f"names called but never imported: {sorted(undefined)}"
