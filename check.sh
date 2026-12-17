#!/usr/bin/env bash
# Every check this repo runs, from abinder1/coding-standards' template (one
# process in every repo). The pre-push hook runs it; the coding-standards skill
# ("Which tests to run") says what a single commit needs. Anything only this
# repo needs goes in check.local.sh, never in here.
set -euo pipefail
cd "$(dirname "$0")"
PYTHON=python3
command -v python3 >/dev/null || PYTHON=python

# 1. Every commit hook on every file: lint, format, Markdown, skills, LaTeX.
pre-commit run --all-files --hook-stage pre-commit

# 2. Python tests with coverage, then 100% of the lines this branch changed.
if git ls-files 'tests/*.py' 'tests/**/*.py' | grep -q .; then
    if ! "$PYTHON" -c "import pytest_cov" 2>/dev/null || ! command -v diff-cover >/dev/null; then
        echo "check.sh needs pytest-cov and diff-cover: pip install pytest-cov diff-cover" >&2
        exit 1
    fi
    "$PYTHON" -m pytest -q --cov --cov-report=xml
    base=$(git symbolic-ref -q --short refs/remotes/origin/HEAD || echo origin/main)
    if git rev-parse --verify -q "$base" >/dev/null; then
        diff-cover coverage.xml --compare-branch="$base" --fail-under=100
    fi
fi

# 3. MATLAB tests from a clean build (a plain "buildtool test" can skip as up
#    to date), where MATLAB is installed (cloud sessions have none: say so).
if [ -f buildfile.m ]; then
    if command -v matlab >/dev/null; then
        matlab -batch "buildtool clean test"
    else
        echo "MATLAB not found here: buildtool clean test skipped; run it on the laptop" >&2
    fi
fi

# 4. This repo's own extra checks.
if [ -f check.local.sh ]; then
    bash check.local.sh
fi
