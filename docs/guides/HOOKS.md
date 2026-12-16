# Git hooks (quick reference)

This repo uses local git hooks for automated checks.

## One-time setup

Windows (PowerShell):

```powershell
pwsh scripts/install_git_hooks.ps1
py -m pip install --user pre-commit
py -m pre_commit run --all-files
```

macOS/Linux (Bash):

```bash
bash scripts/install_git_hooks.sh
python3 -m pip install --user pre-commit
pre-commit run --all-files
```

## Hook behavior

- `pre-commit`: runs `.pre-commit-config.yaml` hooks
  - the coding-standards hooks (abinder1/coding-standards) on the changed lines
    of staged code files: MISS_HIT `mh_style --fix`, `mh_lint` and `mh_metric`
    on `.m`, ruff and mypy on `.py`, codespell and lessons_check on both
  - Markdown, LaTeX and the basic file checks, on whole files
- `commit-msg`: checks the message with gitlint (Chris Beams' seven rules)
  through the coding-standards `commit-message` hook
- `pre-push`: runs `./check.sh`, the check script every repo of Andrew's shares:
  every commit hook on every file, then a fresh MATLAB `buildtool clean test`
  where MATLAB is installed (it says so where it isn't)
- `post-commit`, `post-merge`, `post-checkout`, `post-rewrite`: rebuild the
  mgraph knowledge graph in the background (`mgraph update --background .`).
  These are not in `.githooks/`: install them once per clone with
  `pre-commit install --hook-type post-commit --hook-type post-merge --hook-type post-checkout --hook-type post-rewrite`
  (a Claude Code session does it at its start)

## Notes

- MISS_HIT rules are configured in `miss_hit.cfg`.
- Bypass hooks when necessary with `--no-verify`.
