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

- `pre-commit`: runs `.pre-commit-config.yaml` hooks
  - the coding-standards hooks (abinder1/coding-standards) on every line of
    staged code files (`--whole-files`): MISS_HIT `mh_style --fix`, `mh_lint`
    and `mh_metric` on `.m`, ruff and mypy on `.py`, codespell and lessons_check
    on both
  - Markdown, LaTeX and the basic file checks, on whole files
- `commit-msg`: checks the message with gitlint (Chris Beams' seven rules)
  through the coding-standards `commit-message` hook
- `pre-push`: runs `./check.sh`, the check script every repo of Andrew's shares:
  every commit hook on every file, then a fresh MATLAB `buildtool clean test`
  where MATLAB is installed (it says so where it isn't)
- `post-commit`, `post-merge`, `post-checkout`, `post-rewrite`: rebuild the
  mgraph knowledge graph in the background (`mgraph update --background .`)

## Notes

- A clone whose hooks were once installed by the old `scripts/install_git_hooks`
  scripts keeps their copies as `.git/hooks/*.legacy`, which pre-commit runs
  too, so every hook runs twice. Delete them: `rm .git/hooks/*.legacy`.
- MISS_HIT rules are configured in `miss_hit.cfg`.
- Emergency bypass:
  [`COMMIT_CHECKLIST.md`](COMMIT_CHECKLIST.md#emergency-bypass).
