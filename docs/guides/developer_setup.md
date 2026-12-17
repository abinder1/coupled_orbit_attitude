# Developer setup (Windows)

Quick steps to get the repository ready for development and automated checks.

1. Install the git hooks as [`HOOKS.md`](HOOKS.md) describes (one-time setup).

2. Install the Python test tools:

```powershell
py -m pip install --user pytest pytest-cov diff-cover
```

`pytest`, `pytest-cov` and `diff-cover` run the Python tests in
`tests/scripts/`, which `./check.sh` (the pre-push hook) needs.

The commit hooks style, lint and size-check MATLAB with MISS_HIT, among other
checks; [`HOOKS.md`](HOOKS.md) lists every hook and what it checks.

Project defaults for MISS_HIT are in `miss_hit.cfg`.

The test/coverage report (`scripts/test_report.py`) needs Python 3 on `PATH` (as
`pre-commit` does) and no additional packages. Its `--run` option also needs
`matlab` on `PATH`.

3. Run the Code Analyzer on `toolbox/`:

```powershell
matlab -batch "buildtool check"
```

4. Run the tests: the tests not tagged `Slow`, or all of them from a clean build
   ([`CLAUDE.md`](../../CLAUDE.md#build-and-test) says which a commit needs):

```powershell
matlab -batch "buildtool quick"
matlab -batch "buildtool clean test"
```

5. See repository developer docs and checklist:

- [`HOOKS.md`](HOOKS.md) — the hooks, their one-time setup and what each checks
- [`COMMIT_CHECKLIST.md`](COMMIT_CHECKLIST.md) — concise commit/push checklist
  (Windows-focused)

## Building the derivations

The derivations in `docs/derivations/` build with `latexmk` (order in
[`pulsating_filter_math.md`](pulsating_filter_math.md)). The module's VS Code
settings offer a `pdflatex -> biber -> pdflatex*2` recipe, the default because
every standalone paper but `tether_covariance_effects.tex` has a biblatex
bibliography, and a two-pass `pdflatex` recipe for that paper and `main.tex`.
Open `coupled_orbit_attitude` as the workspace folder to use those settings; a
parent workspace's settings can override them. Automatic cleanup is disabled
because `xr` needs the standalone papers' `.aux` files. `latexmk` requires Perl;
when it is unavailable, the VS Code recipes do not. The `main.tex` compiler
directive avoids an unconditional user-level BibTeX recipe even when the parent
folder is open. It runs one pass per build, so build twice after changes to
resolve cross-references, or select the module's two-pass recipe explicitly.

## CI strategy (local-only)

This repository uses local git hooks, installed through pre-commit (see
[`HOOKS.md`](HOOKS.md)), for automated checks on your machine. This avoids
hosted runner costs and MATLAB licensing issues.

If in future you want remote PR gating or cross-release testing, use a
self-hosted runner with an activated MATLAB license or re-add a workflow and
provide a license secret.
