"""Publish step: convert pipeline outputs into the web release contract."""

from .release import write_release

__all__ = ["write_release"]
