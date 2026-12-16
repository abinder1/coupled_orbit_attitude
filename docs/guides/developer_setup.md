# Developer setup (Windows)

Quick steps to get the repository ready for development and automated checks.

1. Install local git hooks (PowerShell):

```powershell
pwsh scripts/install_git_hooks.ps1
```

2. Install `pre-commit` for formatter + linter hooks:

```powershell
py -m pip install --user pre-commit pytest pytest-cov diff-cover
py -m pre_commit run --all-files
```

`pytest`, `pytest-cov` and `diff-cover` run the Python tests in
`tests/scripts/`, which `./check.sh` (the pre-push hook) needs.

The MATLAB pre-commit pipeline is defined in `.pre-commit-config.yaml` (the
coding-standards hook) and uses:

- `mh_style --fix` (auto-format/style fixes)
- `mh_lint` (lint/static analysis)
- `mh_metric` (size and complexity limits)

[`HOOKS.md`](HOOKS.md) lists every hook and what else each one checks.

Project defaults for MISS_HIT are in `miss_hit.cfg`.

The test/coverage report (`scripts/test_report.py`) needs Python 3 on `PATH`
(already required above for `pre-commit`) and no additional packages. Its
`--run` option also needs `matlab` on `PATH`.

3. Run MATLAB build checks locally (same commands used by hook tasks):

```powershell
pwsh -Command "matlab -batch \"buildtool('check')\""
```

4. Run full tests:

```powershell
pwsh -Command "matlab -batch \"buildtool('test')\""
```

The pre-push hook runs `./check.sh` instead: every commit hook on every file,
then `buildtool clean test`.

5. See repository developer docs and checklist:

- [`HOOKS.md`](HOOKS.md) — hook behavior and installer notes (Windows specifics)
- [`COMMIT_CHECKLIST.md`](COMMIT_CHECKLIST.md) — concise commit/push checklist
  (Windows-focused)

## Building the derivations

The derivations in `docs/derivations/` build with `latexmk` (order in
[`pulsating_filter_math.md`](pulsating_filter_math.md)). The module's VS Code
settings offer a two-pass `pdflatex` recipe for `main.tex` and a separate
`pdflatex -> biber -> pdflatex*2` recipe for standalone papers with
bibliographies. Open `coupled_orbit_attitude` as the workspace folder to use
those settings; a parent workspace's settings can override them. Automatic
cleanup is disabled because `xr` needs the standalone papers' `.aux` files.
`latexmk` requires Perl; when it is unavailable, the VS Code recipes do not. The
`main.tex` compiler directive avoids an unconditional user-level BibTeX recipe
even when the parent folder is open. It runs one pass per build, so build twice
after changes to resolve cross-references, or select the module's two-pass
recipe explicitly.

## CI strategy (local-only)

This repository uses local hooks (`.githooks/pre-commit`, `.githooks/commit-msg`
and `.githooks/pre-push`) for automated checks on your machine. This avoids
hosted runner costs and MATLAB licensing issues.

If in future you want remote PR gating or cross-release testing, use a
self-hosted runner with an activated MATLAB license or re-add a workflow and
provide a license secret.

If you need to bypass hooks for a one-off commit or push, use `--no-verify` with
`git commit` or `git push`.
