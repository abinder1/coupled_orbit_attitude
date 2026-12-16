# Commit & Push Checklist (Windows)

Use this as a quick pre-flight list before committing.

## Automated (when hooks are installed)

- `pre-commit`: the coding-standards hooks on staged files
- `commit-msg`: gitlint on the commit message
- `pre-push`: `./check.sh` (every commit hook on every file, then
  `buildtool clean test`)

[`HOOKS.md`](HOOKS.md) lists what each hook checks.

## Manual checks

- [ ] Update docs/experiments if behavior changed
- [ ] Add or update tests for new functionality
- [ ] Update `CHANGELOG.md` / version metadata when applicable
- [ ] Smoke-test key example(s) when behavior changed

## One-time setup (per clone)

```powershell
pwsh scripts/install_git_hooks.ps1
py -m pip install --user pre-commit
py -m pre_commit run --all-files
```

## Run checks manually (optional)

```powershell
pwsh -Command "matlab -batch \"buildtool('check')\""
pwsh -Command "matlab -batch \"buildtool('test')\""
```

## Emergency bypass

```powershell
git commit -m "..." --no-verify
git push --no-verify
```
