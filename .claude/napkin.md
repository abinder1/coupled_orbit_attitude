# Napkin Runbook

## Curation Rules

- Re-prioritize on every read.
- Keep recurring, high-value notes only.
- Max 10 items per category.
- Each item includes date + "Do instead".

## Execution & Validation (Highest Priority)

1. **[2026-12-15] Cloud sessions have no MATLAB**

   Do instead: there, make no `.m` logic change (a comment-only edit is fine).
   Put every `.m` logic change in a plan plus a laptop warm-start prompt, and
   keep the pull request a draft until `buildtool clean test` has passed on the
   laptop.

2. **[2026-12-15] pin-check moves an older pin as soon as a release is out**

   It asks GitHub at every commit and in `./check.sh`. Do instead:
   `.git/coding-standards-pin-check` only caches main's release; leave it alone.

3. **[2026-12-16] mh_metric counts outputs as parameters and help as lines**

   Do instead: trim help that repeats the `arguments` block before splitting
   code.

4. **[2026-12-16] Refactor output checks need every figure property**

   Do instead: snapshot figures with get() of every object (drop graphics
   handles and `*Fcn`/`*Callback`, which change run to run) and compare with
   `isequaln`; a short property list missed a LineWidth change. Compare PNGs by
   pixels, not bytes: two runs of the same commit give identical data and
   pixels, but different file bytes. Except see-through fills (`FaceAlpha`): two
   runs of one script differ in a few hundred pixels where bands overlap
   (2026-12-30), so compare such figures with a rerun of the old code, not a
   saved PNG, and expect that noise.

5. **[2026-12-28] A test file with a syntax error is skipped, not failed**

   `testsuite` only warns, and the run still says every test passed. Do instead:
   after changing or merging a test file, check that its class is in the run.

6. **[2026-12-28] Every toolbox edit makes the compiled integrations stale**

   The tests then check the MATLAB source only. Do instead: after changing code
   that `coa.compiled.kernel` uses, run `buildtool compile`, then the tests, and
   check that none of `CompiledCodeTest` is skipped.

## Shell & Command Reliability

1. **[2026-12-16] No hooks and no graph when pre-commit is off PATH at start**

   Do instead: the session-start hook quietly skips installing hooks when
   `pre-commit` is not on PATH (it lives in `~/.venvs/cs/bin`). At session start
   check `ls .git/hooks/post-commit graphify-out/graph.json`. If either is
   missing, run `pre-commit install` with that venv on PATH, then
   `mgraph update .`, and query the graph before grepping.

2. **[2026-12-16] Old installer copies make every hook run twice**

   Do instead: pre-commit alone installs the hooks now. In an older clone,
   `ls .git/hooks/*.legacy` shows copies the deleted `scripts/install_git_hooks`
   scripts left, which pre-commit still runs: delete them.

3. **[2026-12-15] A shallow cloud clone tracks only main**

   Do instead: `git remote set-branches --add origin <branch>`, then
   `git fetch --depth=200 origin <branch>`.

4. **[2026-12-16] Windows MATLAB on a WSL checkout**

   Do instead: give a worktree MATLAB reads a real submodule checkout, not a
   symlink (MATLAB cannot follow WSL symlinks). Git called from MATLAB needs
   `-c safe.directory=*` (Windows git refuses WSL-owned checkouts), and its
   `system()` output starts with cmd.exe's UNC-folder warning: strip it, as
   `ephemerisHaloSupport.repositoryState` does.

5. **[2026-12-21] mdformat reformats the CHANGELOG list around a new line**

   Do instead: add the line after the blank line under `## [Unreleased]`.

6. **[2026-12-28] MATLABs started together from WSL can fail to start**

   The error is `UtilAcceptVsock ... accept4 failed`. Do instead: start parallel
   runs 2 s apart, four at most, and count the results that came back.

## User Directives

1. **[2026-12-12] kalman-bucy-demo and lunar-pnt-dop stay prototype branches**

   Do instead: never merge them into main; merge main into them to keep them
   current.
