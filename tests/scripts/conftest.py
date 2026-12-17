"""Shared fixtures for the tests of scripts/: each script loaded as a module by its path."""

import importlib.util
from pathlib import Path
from types import ModuleType

import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"


@pytest.fixture
def scripts_folder() -> Path:
    """The repository's scripts/ folder, which holds test_report.py and its page."""
    return SCRIPTS


@pytest.fixture
def report() -> ModuleType:
    """scripts/test_report.py, freshly loaded so a test's monkeypatching can't leak into the next."""
    spec = importlib.util.spec_from_file_location("test_report", SCRIPTS / "test_report.py")
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
