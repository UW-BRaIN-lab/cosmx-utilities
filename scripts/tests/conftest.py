"""Pytest fixtures for this test directory."""

from pathlib import Path

import pytest


@pytest.fixture
def tmp(tmp_path: Path) -> Path:
    """Fresh temporary directory, matching the Path each file's __main__ block passes in."""
    return tmp_path
