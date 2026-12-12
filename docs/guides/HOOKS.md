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
  - the coding-standards hooks (abinder1/coding-standards: MISS_HIT
    `mh_style --fix`, `mh_lint` and `mh_metric` on the changed lines of staged
    `.m` files, plus Markdown, LaTeX and the basic file checks)
- `pre-push`: runs `./check.sh`, the check script every repo of Andrew's shares:
  every commit hook on every file, then a fresh MATLAB `buildtool clean test`

## Notes

- MISS_HIT rules are configured in `miss_hit.cfg`.
- Bypass hooks when necessary with `--no-verify`.
