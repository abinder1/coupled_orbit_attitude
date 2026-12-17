# Commit & Push Checklist (Windows)

Use this as a quick pre-flight list before committing.

## Automated (when hooks are installed)

The git hooks check every commit, commit message and push;
[`HOOKS.md`](HOOKS.md) lists what each one checks.

## Manual checks

- [ ] Update docs/experiments if behavior changed
- [ ] Add or update tests for new functionality
- [ ] Update `CHANGELOG.md` / version metadata when applicable
- [ ] Smoke-test key example(s) when behavior changed

## One-time setup (per clone)

Install the hooks as [`HOOKS.md`](HOOKS.md) describes.

## Run checks manually (optional)

The Code Analyzer, the tests not tagged `Slow`, and every test from a clean
build; [`CLAUDE.md`](../../CLAUDE.md#build-and-test) says which tests a commit
needs.

```powershell
matlab -batch "buildtool check"
matlab -batch "buildtool quick"
matlab -batch "buildtool clean test"
```

## Emergency bypass

```powershell
git commit -m "..." --no-verify
git push --no-verify
```
