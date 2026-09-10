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

check: lint typecheck test

build:
	python -m build

clean:
	rm -rf build dist .pytest_cache .mypy_cache .ruff_cache
