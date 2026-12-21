# Git hooks (quick reference)

This repo's automated checks are git hooks that the pre-commit framework
installs and runs, all configured in `.pre-commit-config.yaml`.

## One-time setup (per clone)

Install pre-commit, then let it install every hook below (the config's
`default_install_hook_types` lists them, so one command covers them all), then
run the commit hooks once over every file:

```bash
python3 -m pip install --user pre-commit   # Windows: py -m pip install --user pre-commit
pre-commit install
pre-commit run --all-files
```

A Claude Code session runs `pre-commit install` itself when it starts.

## Hook behavior

Each stage runs these hooks, by their id in `.pre-commit-config.yaml`:

- `pre-commit`, on the staged files:
  - `coding-standards` (abinder1/coding-standards) on every line of staged code
    files (`--whole-files`): MISS_HIT `mh_style --fix`, `mh_lint` and
    `mh_metric` on `.m`, ruff and mypy on `.py`, codespell and lessons_check on
    both
  - `markdown-format` (mdformat) and `markdown-lint` (rumdl) on Markdown,
    `tex-fmt` on LaTeX, `shell-format` (shfmt) and `shell-lint` (shellcheck) on
    shell scripts
  - `end-of-file-fixer`, `trailing-whitespace`, `check-yaml`,
    `check-added-large-files`, `check-json`, `pretty-format-json` and
    `check-merge-conflict`, the basic file checks
  - `pin-check`, which moves the coding-standards pin to its newest release, and
    `install-check`, which brings the files its installer owns (such as
    `check.sh`) to the pinned release
  - `commit-checks` on the commit as a whole (a pin move stands alone, no stale
    names; notes on size and repeated constants) and `gitleaks` for keys and
    passwords
  - `check-hooks-apply`, which checks that every hook matches some file
- `commit-msg`: `commit-message` checks the message with gitlint (Chris Beams'
  seven rules)
- `pre-push`:
  - `jscpd` writes a report of copied Python and MATLAB code, which
    `branch-checks` reads with the rest of the pushed branch (notes only, it
    never blocks)
  - `check-before-push` runs `./check.sh`, the check script every repo of
    Andrew's shares. It stops on uncommitted or untracked files and on
    unsquashed `fixup!`/`squash!`/`amend!` commits, runs every commit hook on
    every file, runs pytest with coverage and needs `diff-cover` to find 100% of
    the branch's changed Python lines covered, then runs a fresh MATLAB
    `buildtool clean test` where MATLAB is installed (it says so where it isn't)
- `post-commit`, `post-merge`, `post-checkout`, `post-rewrite`: `mgraph-update`
  rebuilds the mgraph knowledge graph in the background
  (`mgraph update --background .`)

## Notes

- A clone whose hooks were once installed by the old `scripts/install_git_hooks`
  scripts keeps their copies as `.git/hooks/*.legacy`, which pre-commit runs
  too, so every hook runs twice. Delete them: `rm .git/hooks/*.legacy`.
- MISS_HIT rules are configured in `miss_hit.cfg`.
- Emergency bypass:
  [`COMMIT_CHECKLIST.md`](COMMIT_CHECKLIST.md#emergency-bypass).
