.PHONY: dev test lint format typecheck check build clean

dev:
	python -m pip install -e ".[dev]"

test:
	pytest

# Read-only: must match exactly what CI runs (no --fix).
lint:
	ruff check src tests
	ruff format --check src tests

format:
	ruff check --fix src tests
	ruff format src tests

typecheck:
	mypy

# mypy is clean (2026-09-13); the gate now runs the types as well. Keep it clean: a new
# error means a real one, not a known one.
check: lint typecheck test

build:
	python -m build

clean:
	rm -rf build dist .pytest_cache .mypy_cache .ruff_cache
