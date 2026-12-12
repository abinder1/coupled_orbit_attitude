"""Claude Code hook: check every file Claude edits against the lessons.

Installed into a repo's `.claude/hooks/` by `install.py`, next to
`lessons_check.py`. Claude Code runs it in two ways (see
`claude_settings.json`):

    hook.py                  after each Edit or Write (PostToolUse). Reads the
                             tool call as JSON on stdin, checks the edited file
                             and, if anything fails, prints the problems to
                             stderr and exits 2, which hands them back to
                             Claude to fix before it carries on.
    hook.py --session-start  at the start of a session (SessionStart). Prints
                             a reminder that Claude Code adds to its context.

Checks on a Python file: ruff (lint), ruff format (only when the repo's ruff
config has a [format] section), mypy (only when the repo has a mypy.ini) and
lessons_check. On a MATLAB file: MISS_HIT's mh_style, mh_lint and mh_metric
(only when the repo has a miss_hit.cfg) and lessons_check. A tool that isn't
installed is skipped with a one-line note, never treated as a failure.

New code must be clean; old code is only reported. A finding blocks the edit
when it sits on a line changed since the last commit (every line of a new
file counts as changed). Findings elsewhere in the file go back to Claude as
non-blocking context, so a one-line fix never turns into a forced rewrite of
an old file. File-level findings with no line number (a missing copyright
notice, the formatter's diff) block only in a new file.
"""

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

# lessons_check sits next to this file both here and in installed repos.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import lessons_check

BLOCKING_EXIT = 2  # Claude Code shows stderr to Claude only on exit code 2
MAX_NOTES = 8  # pre-existing findings shown as context, so old files stay readable

# "path:line:" at the start of a finding, as ruff, mypy, MISS_HIT (--brief)
# and lessons_check print it. Paths are relative, so a Windows drive colon
# can't confuse it.
FINDING_LINE = re.compile(r"^.+?\.(?:py|m):(\d+):")

SESSION_REMINDER = """\
Coding standards for this repo (Andrew, Dec 2026):
- Load the ponytail skill before writing code; its Lessons section is binding.
  Priority order: legibility, then modularity, then simplicity.
- Every Edit or Write runs ruff, mypy, MISS_HIT and lessons_check on the file;
  fix what they report before moving on.
- After each finished piece of work and at the end of the session, offer
  Andrew the #lesson tag menu (TAGS.md in abinder1/coding-standards).
"""


# --------------------------------------------------------------------------
# Finding the repo's own configuration
# --------------------------------------------------------------------------


def repo_root(path: Path) -> Path:
    """The nearest folder above `path` that holds .git (or `path`'s folder)."""
    for folder in [path.parent, *path.parents]:
        if (folder / ".git").exists():
            return folder
    return path.parent


def ruff_formats(root: Path) -> bool:
    """True when the repo opted into ruff's formatter with a [format] section."""
    for name in ("ruff.toml", ".ruff.toml"):
        config = root / name
        if config.exists() and "[format]" in config.read_text(encoding="utf-8"):
            return True

    pyproject = root / "pyproject.toml"
    return pyproject.exists() and "[tool.ruff.format]" in pyproject.read_text(encoding="utf-8")


def changed_lines(path: Path, root: Path) -> set[int] | None:
    """Line numbers changed since the last commit, or None for a new file.

    A file git doesn't track yet (or a folder that isn't a repo) is all new.
    """
    relative = str(path.relative_to(root))
    tracked = subprocess.run(["git", "-C", str(root), "ls-files", "--error-unmatch", relative], capture_output=True)
    if tracked.returncode != 0:
        return None

    diff = subprocess.run(
        ["git", "-C", str(root), "diff", "-U0", "HEAD", "--", relative],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    ).stdout

    # Each hunk header "@@ -a,b +start,count @@" names the new lines.
    lines: set[int] = set()
    for start, count in re.findall(r"^@@ -\S+ \+(\d+)(?:,(\d+))? @@", diff, re.MULTILINE):
        first, length = int(start), int(count or "1")
        lines.update(range(first, first + length))

    return lines


# --------------------------------------------------------------------------
# Running the tools
# --------------------------------------------------------------------------


def run(command: list[str], root: Path) -> str:
    """Run one checker from the repo root; return its output if it failed.

    A missing tool returns a note rather than failing the edit: the hook
    must never block work just because a laptop lacks a linter.
    """
    if shutil.which(command[0]) is None:
        print(f"note: {command[0]} isn't installed; skipped", file=sys.stderr)
        return ""

    result = subprocess.run(command, cwd=root, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if result.returncode == 0:
        return ""

    return (result.stdout + result.stderr).strip()


def python_problems(path: Path, root: Path) -> list[str]:
    """Ruff lint, ruff format and mypy, each where the repo asks for it."""
    problems = [run(["ruff", "check", "--quiet", "--output-format", "concise", str(path)], root)]

    if ruff_formats(root):
        problems.append(run(["ruff", "format", "--diff", str(path)], root))

    if (root / "mypy.ini").exists():
        problems.append(run(["mypy", "--follow-imports=silent", "--no-error-summary", str(path)], root))

    return problems


def matlab_problems(path: Path, root: Path) -> list[str]:
    """MISS_HIT style and lint, when the repo has a miss_hit.cfg."""
    if not (root / "miss_hit.cfg").exists():
        return []

    return [
        run(["mh_style", "--brief", str(path)], root),
        run(["mh_lint", "--brief", str(path)], root),
        run(["mh_metric", "--ci", "--brief", str(path)], root),
    ]


def findings(relative: Path, root: Path) -> list[str]:
    """Every finding for one file, one per line, without tool summaries.

    Tools run from the repo root on the relative path, so every finding
    starts with that same relative path.
    """
    if relative.suffix == ".py":
        outputs = python_problems(relative, root)
    elif relative.suffix == ".m":
        outputs = matlab_problems(relative, root)
    else:
        return []

    lessons = lessons_check.check_file(root / relative)
    outputs += [str(f._replace(path=str(relative))) for f in lessons]

    # Drop the tools' closing summaries ("Found 3 errors.", "MISS_HIT ... Summary").
    lines = [line for output in outputs for line in output.splitlines()]
    return [line for line in lines if line.strip() and not re.match(r"(Found \d|MISS_HIT )", line)]


def check(path: Path) -> tuple[list[str], list[str]]:
    """Split one file's findings into (blocking, pre-existing notes)."""
    root = repo_root(path)
    found = findings(path.relative_to(root), root)

    # A new file is all new code: everything in it blocks.
    changed = changed_lines(path, root)
    if changed is None:
        return found, []

    blocking: list[str] = []
    notes: list[str] = []
    for finding in found:
        match = FINDING_LINE.match(finding)
        line = int(match.group(1)) if match else 0
        (blocking if line in changed else notes).append(finding)

    return blocking, notes


# --------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------


def main(argv: list[str], stdin_text: str) -> int:
    """Handle one hook call; return the exit code Claude Code should see."""
    if "--session-start" in argv:
        print(SESSION_REMINDER)
        return 0

    # PostToolUse sends the tool call; Edit and Write both carry file_path.
    call = json.loads(stdin_text or "{}")
    file_path = call.get("tool_input", {}).get("file_path")
    if not file_path or not Path(file_path).exists():
        return 0

    blocking, notes = check(Path(file_path).resolve())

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


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:], sys.stdin.read()))
