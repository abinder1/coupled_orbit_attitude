#!/usr/bin/env bash
# Every check this repo runs, from abinder1/coding-standards' template (one
# process in every repo). The pre-push hook runs it; the coding-standards skill
# ("Which tests to run") says what a single commit needs. Anything only this
# repo needs goes in check.local.sh, never in here.
set -euo pipefail
cd "$(dirname "$0")"
# Windows' Store shortcut named python3 is found but doesn't run, so try it.
PYTHON=python3
$PYTHON -c '' >/dev/null 2>&1 || PYTHON=python
# The branch this work merges into: the fixup check and changed-line coverage compare against it.
base=$(git symbolic-ref -q --short refs/remotes/origin/HEAD || echo origin/main)

# 0. A clean tree, so the checks see exactly what will be pushed: a file left
#    uncommitted or untracked could make them pass on work the push leaves out.
if [ -n "$(git status --porcelain)" ]; then
    echo "check.sh checks only committed work; commit or stash these first:" >&2
    git status --short >&2
    exit 1
fi
tested_commit=$(git rev-parse HEAD)

# 1. No "fixup!", "squash!" or "amend!" commit left to fold in. gitlint lets
#    them through at commit time so `git commit --fixup` works; this stops them
#    landing unsquashed.
if git rev-parse --verify -q "$base" >/dev/null; then
    unsquashed=$(git log --format='%h %s' "$base..HEAD" | grep -E '^[0-9a-f]+ (fixup|squash|amend)! ' || true)
    if [ -n "$unsquashed" ]; then
        echo "check.sh refuses commits still to be squashed; fold them in with" >&2
        echo "GIT_SEQUENCE_EDITOR=: git rebase -i --autosquash $base" >&2
        echo "$unsquashed" >&2
        exit 1
    fi
fi

# 2. Every commit hook on every file: lint, format, Markdown, skills, LaTeX.
pre-commit run --all-files --hook-stage pre-commit

# 3. Python tests with coverage, then 100% of the lines this branch changed.
if [ -n "$(git ls-files 'tests/*.py' 'tests/**/*.py')" ]; then
    if ! "$PYTHON" -c "import pytest_cov" 2>/dev/null || ! command -v diff-cover >/dev/null; then
        echo "check.sh needs pytest-cov and diff-cover: pip install pytest-cov diff-cover" >&2
        exit 1
    fi
    "$PYTHON" -m pytest -q --cov --cov-report=xml
    if git rev-parse --verify -q "$base" >/dev/null; then
        diff-cover coverage.xml --compare-branch="$base" --fail-under=100
    fi
fi

# 4. MATLAB tests from a clean build (a plain "buildtool test" can skip as up
#    to date), where MATLAB is installed (cloud sessions have none: say so).
matlab_skipped=false
if [ -f buildfile.m ]; then
    if command -v matlab >/dev/null; then
        matlab -batch "buildtool clean test"
    else
        matlab_skipped=true
        echo "MATLAB not found here: buildtool clean test skipped; run it on the laptop" >&2
    fi
fi

# 5. This repo's own extra checks.
if [ -f check.local.sh ]; then
    bash check.local.sh
fi

# 6. The commit that passed, kept inside .git for coding_standards.pr.ready.
#    A run that skipped the MATLAB tests didn't pass everything, and one whose
#    files changed meanwhile may not have tested that commit: neither leaves one.
if [ "$(git rev-parse HEAD)" != "$tested_commit" ] || [ -n "$(git status --porcelain)" ]; then
    echo "check.sh passed, but a commit or file changed while it ran: no pass recorded; run it again" >&2
elif [ "$matlab_skipped" = false ]; then
    echo "$tested_commit" >"$(git rev-parse --git-path check-passed)"
fi
