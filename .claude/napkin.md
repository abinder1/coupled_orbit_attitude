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

2. **[2026-12-16] A clone without submodules fails `./check.sh`**

   SharedToolingTest compares `miss_hit.cfg` with emframe's copy in
   `external/ephem_integrator`, which is empty until the submodule is fetched.
   Do instead: clone with `git clone --recurse-submodules`, or run
   `git submodule update --init --recursive` in a clone that lacks it.

3. **[2026-12-15] The commit hook hides old findings (changed lines only)**

   Do instead: to see every finding, install coding-standards
   (`pip install git+https://github.com/abinder1/coding-standards`) and run
   `cs-hook --whole-files $(git ls-files '*.py' '*.m')`.

4. **[2026-12-15] pin-check rewrites an older pin in every fresh checkout**

   Do instead: commit the pin move first, so `./check.sh` passes on a clean
   worktree of each later commit. It asks GitHub once a day, and the marker is
   shared by every worktree of the clone: delete
   `.git/coding-standards-pin-check` to make it ask again.

5. **[2026-12-16] mh_metric counts outputs as parameters and help as lines**

   Do instead: count inputs plus outputs against the limit of 7 (name-value
   options count as one input), and count help comments in the 80-line function
   limit; trim help that repeats the `arguments` block before splitting code.

6. **[2026-12-16] Refactor output checks need every figure property**

   Do instead: snapshot figures with get() of every object (drop graphics
   handles and `*Fcn`/`*Callback`, which change run to run) and compare with
   `isequaln`; a short property list missed a LineWidth change. Compare PNGs by
   pixels, not bytes, and expect the three tetherFilterDemo prediction-history
   PNGs to differ by a few pixels between runs of the same commit.

7. **[2026-12-16] MISS_HIT syntax limits**

   Do instead: write name-value calls as quoted `"name", value` pairs
   (`mh_style` rejects `name=value`), and put a `%| pragma Justify(metric, ...)`
   line after the `arguments` block (before it, MISS_HIT fails to parse).

## Shell & Command Reliability

1. **[2026-12-16] No hooks and no graph when pre-commit is off PATH at start**

   Do instead: the session-start hook quietly skips installing hooks when
   `pre-commit` is not on PATH (it lives in `~/.venvs/cs/bin`). At session start
   check `ls .git/hooks/post-commit graphify-out/graph.json`. If either is
   missing, run the hook's `pre-commit install --hook-type ...` line with that
   venv on PATH, then `mgraph update .`, and query the graph before grepping.

2. **[2026-12-15] Installing hooks both ways runs every hook twice**

   Do instead: a Claude Code session already installs the hooks through
   pre-commit when it starts, so never also run `scripts/install_git_hooks.sh`
   in a clone Claude uses: pre-commit keeps the script's copies as `.legacy` and
   runs them too. `ls .git/hooks/*.legacy` shows a clone that has both.

3. **[2026-12-15] A shallow cloud clone tracks only main**

   Do instead: `git remote set-branches --add origin <branch>`, then
   `git fetch --depth=200 origin <branch>`.

4. **[2026-12-16] Windows MATLAB on a WSL checkout**

   Do instead: give a worktree MATLAB reads a real submodule checkout, not a
   symlink (MATLAB cannot follow WSL symlinks). Git called from MATLAB needs
   `-c safe.directory=*` (Windows git refuses WSL-owned checkouts), and its
   `system()` output starts with cmd.exe's UNC-folder warning: strip it, as
   `ephemerisHaloSupport.repositoryState` does.

## User Directives

1. **[2026-12-12] kalman-bucy-demo and lunar-pnt-dop stay prototype branches**

   Do instead: never merge them into main; merge main into them to keep them
   current.
