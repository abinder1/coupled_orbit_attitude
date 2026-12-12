"""Claude Code and git hook: hold every edit and commit to the coding standards.

Installed into a repo's `.claude/hooks/` by `install.py`, with `checks.py`,
`git_changes.py`, `lessons_check.py` and the coding-standards `ruff.toml`.
It runs in three ways:

    hook.py                  Claude Code, after each Edit or Write (PostToolUse).
                             Reads the tool call as JSON on stdin and checks the
                             edited file. New problems go to stderr with exit 2,
                             which hands them back to Claude to fix; older
                             problems in the file go back as non-blocking context.
    hook.py --session-start  Claude Code, at session start. Prints a reminder for
                             Claude's context and installs the pre-commit git hook
                             if the repo has a config but no hook yet.
    hook.py --staged [FILE]  The pre-commit framework, at every commit (yours,
                             Copilot's or Claude's). Checks the files pre-commit
                             passes (its files/exclude patterns choose them), or
                             every staged .py and .m file when none are given,
                             and fails the commit on new problems.

What gets checked, and why old code never blocks: see checks.py.
"""

import json
import sys
from pathlib import Path

# The other modules sit next to this file, both here and in installed repos.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from checks import autofix, check
from git_changes import current_repo, ensure_pre_commit, staged_sources

BLOCKING_EXIT = 2  # Claude Code shows stderr to Claude only on exit code 2
COMMIT_BLOCKED = 1  # any non-zero exit stops a commit
MAX_NOTES = 8  # pre-existing findings shown as context, so old files stay readable

SESSION_REMINDER = """\
Coding standards for this repo (Andrew, Dec 2026):
- Load the ponytail skill before writing code; its Lessons section is binding.
  Priority order: legibility, then modularity, then simplicity.
- Every Edit or Write runs ruff, mypy, MISS_HIT, codespell and lessons_check on the
  file; fix what they report on lines you changed before moving on.
- After each finished piece of work and at the end of the session, offer
  Andrew the #lesson tag menu (TAGS.md in abinder1/coding-standards).
"""


# --------------------------------------------------------------------------
# The three ways the hook runs
# --------------------------------------------------------------------------


def session_start(root: Path) -> int:
    """Print the reminder, and set up commit-time checks on a fresh clone."""
    note = ensure_pre_commit(root)
    print(SESSION_REMINDER + (f"- {note}\n" if note else ""))
    return 0


def after_edit(file_path: str) -> int:
    """Fix what the tools can in a new file, then block on new problems only."""
    path = Path(file_path).resolve()
    if autofix(path):
        print(f"note: the linters auto-fixed {file_path}; re-read it before editing again", file=sys.stderr)

    blocking, notes = check(path)

    if blocking:
        print(f"Coding standards: fix these in {file_path} before moving on.", file=sys.stderr)
        print("\n".join(blocking), file=sys.stderr)
        return BLOCKING_EXIT

    # Old problems elsewhere in the file: tell Claude, don't block.
    if notes:
        shown = notes[:MAX_NOTES]
        more = f" (+{len(notes) - MAX_NOTES} more)" if len(notes) > MAX_NOTES else ""
        context = f"Pre-existing findings in {file_path}, not blocking{more}:\n" + "\n".join(shown)
        output = {"hookSpecificOutput": {"hookEventName": "PostToolUse", "additionalContext": context}}
        print(json.dumps(output))

    return 0


def before_commit(root: Path, names: list[str]) -> int:
    """Check the named files (else every staged source file); stop the commit on new problems.

    pre-commit stashes unstaged edits first, so the tools see what is staged.
    """
    staged = [root / name for name in names] if names else staged_sources(root)

    # Fixers changed a new file: like any pre-commit fixer, stop so it can be re-staged.
    fixed = [path for path in staged if autofix(path)]
    if fixed:
        fixed_names = ", ".join(str(path.relative_to(root)) for path in fixed)
        print(f"Coding standards auto-fixed {fixed_names}: review, git add, and commit again.", file=sys.stderr)
        return COMMIT_BLOCKED

    blocking = [finding for path in staged for finding in check(path)[0]]
    if not blocking:
        return 0

    print("Coding standards: fix these before committing.", file=sys.stderr)
    print("\n".join(blocking), file=sys.stderr)
    return COMMIT_BLOCKED


# --------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------


def main(argv: list[str], stdin_text: str) -> int:
    """Dispatch one hook call; return the exit code the caller should see."""
    if "--session-start" in argv:
        return session_start(current_repo())

    if "--staged" in argv:
        names = [arg for arg in argv if arg != "--staged"]
        return before_commit(current_repo(), names)

    # PostToolUse sends the tool call; Edit and Write both carry file_path.
    call = json.loads(stdin_text or "{}")
    file_path = call.get("tool_input", {}).get("file_path")
    if not file_path or not Path(file_path).exists():
        return 0

    return after_edit(file_path)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:], sys.stdin.read()))
