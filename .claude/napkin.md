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

2. **[2026-12-15] The commit hook hides old findings (changed lines only)**

   Do instead: to see every finding, install coding-standards
   (`pip install git+https://github.com/abinder1/coding-standards`) and run
   `cs-hook --whole-files $(git ls-files '*.py' '*.m')`.

3. **[2026-12-15] pin-check rewrites an older pin in every fresh checkout**

   Do instead: commit the pin move first, so `./check.sh` passes on a clean
   worktree of each later commit. It asks GitHub once a day, and the marker is
   shared by every worktree of the clone: delete
   `.git/coding-standards-pin-check` to make it ask again.

4. **[2026-12-16] mh_metric counts outputs as parameters and help as lines**

   Do instead: count inputs plus outputs against the limit of 7 (name-value
   options count as one input), and count help comments in the 80-line function
   limit; trim help that repeats the `arguments` block before splitting code.

## Shell & Command Reliability

1. **[2026-12-15] Installing hooks both ways runs every hook twice**

   Do instead: a Claude Code session already installs the hooks through
   pre-commit when it starts, so never also run `scripts/install_git_hooks.sh`
   in a clone Claude uses: pre-commit keeps the script's copies as `.legacy` and
   runs them too. `ls .git/hooks/*.legacy` shows a clone that has both.

2. **[2026-12-15] A shallow cloud clone tracks only main**

   Do instead: `git remote set-branches --add origin <branch>`, then
   `git fetch --depth=200 origin <branch>`.

## User Directives

1. **[2026-12-12] kalman-bucy-demo and lunar-pnt-dop stay prototype branches**

   Do instead: never merge them into main; merge main into them to keep them
   current.
