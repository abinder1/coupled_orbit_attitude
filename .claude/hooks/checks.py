"""Run the standard tools and lessons_check on one file, and sort what they find.

    autofix   let the tools fix a new file themselves (old files are left alone)
    findings  every finding for one file, one per line
    check     the same findings split into (blocking, pre-existing notes)

Python: ruff with the coding-standards rules (.claude/hooks/ruff.toml when
installed, else the repo's own config), ruff format (only when the repo's
config has a [format] section), mypy (only with a mypy.ini) and codespell.
MATLAB: MISS_HIT's mh_style, mh_lint and mh_metric (only with a miss_hit.cfg)
and codespell. Both: lessons_check. A tool that isn't installed is skipped
with a note, never treated as a failure.

New code must be clean; old code is only reported. A finding blocks when it
sits on a line changed since the last commit (all of a new file). File-level
findings with no line number (a missing copyright notice, the formatter's
diff) block only in a new file.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import lessons_check
from git_changes import changed_lines, repo_root

# "path:line:" at the start of a finding, as ruff, mypy, MISS_HIT (--brief),
# codespell and lessons_check print it. Paths are relative, so a Windows
# drive colon can't confuse it.
FINDING_LINE = re.compile(r"^.+?\.(?:py|m):(\d+):")

# The coding-standards rule set, installed next to the hook.
STANDARDS_RUFF = Path(".claude") / "hooks" / "ruff.toml"


# --------------------------------------------------------------------------
# Running one tool
# --------------------------------------------------------------------------


def run(command: list[str], root: Path) -> str:
    """Run one checker from the repo root; return its output if it failed.

    A missing tool returns a note rather than failing the edit: the hook
    must never block work just because a laptop lacks a linter.
    """
    if shutil.which(command[0]) is None:
        print(f"note: {command[0]} isn't installed; skipped", file=sys.stderr)
        return ""

    result = subprocess.run(
        command, cwd=root, capture_output=True, text=True, encoding="utf-8", errors="replace", check=False
    )
    if result.returncode == 0:
        return ""

    return (result.stdout + result.stderr).strip()


def ruff_formats(root: Path) -> bool:
    """True when the repo opted into ruff's formatter with a [format] section."""
    for name in ("ruff.toml", ".ruff.toml"):
        config = root / name
        if config.exists() and "[format]" in config.read_text(encoding="utf-8"):
            return True

    pyproject = root / "pyproject.toml"
    return pyproject.exists() and "[tool.ruff.format]" in pyproject.read_text(encoding="utf-8")


def is_test(path: Path) -> bool:
    """True for a test file: under a tests/ folder or named test_*.py."""
    return "tests" in path.parts or path.name.startswith("test_")


def ruff(root: Path, *args: str) -> list[str]:
    """A ruff command using the coding-standards rules when the hook installed them."""
    command = ["ruff", *args]
    if (root / STANDARDS_RUFF).exists():
        command += ["--config", str(STANDARDS_RUFF)]
    return command


# --------------------------------------------------------------------------
# Tools per language
# --------------------------------------------------------------------------


def python_problems(path: Path, root: Path) -> list[str]:
    """Ruff lint (coding-standards rules), ruff format and mypy, where the repo asks."""
    problems = [run([*ruff(root, "check", "--quiet", "--output-format", "concise"), str(path)], root)]

    if ruff_formats(root):
        problems.append(run(["ruff", "format", "--diff", str(path)], root))

    # Tests may stay untyped (mypy.ini), but mypy can't tell a lone test file is one.
    if (root / "mypy.ini").exists() and not is_test(path):
        problems.append(run(["mypy", "--follow-imports=silent", "--no-error-summary", str(path)], root))

    return problems


def matlab_problems(path: Path, root: Path) -> list[str]:
    """MISS_HIT style, lint and metrics, when the repo has a miss_hit.cfg."""
    if not (root / "miss_hit.cfg").exists():
        return []

    return [
        run(["mh_style", "--brief", str(path)], root),
        run(["mh_lint", "--brief", str(path)], root),
        run(["mh_metric", "--ci", "--brief", str(path)], root),
    ]


# --------------------------------------------------------------------------
# Fixing before reporting
# --------------------------------------------------------------------------


def autofix(path: Path) -> bool:
    """Let the tools fix what they safely can in a new file; True if it changed.

    Only new files: reformatting an old file whenever one line changes would
    bury that change in a reformatting diff and break atomic commits.
    """
    # Old files (git already tracks them) are only reported, never rewritten.
    root = repo_root(path)
    if changed_lines(path, root) is not None:
        return False

    # Remember the file, to tell afterwards whether any tool changed it.
    before = path.read_bytes()
    relative = str(path.relative_to(root))

    # Python: ruff's safe lint fixes, then its formatter where the repo uses it.
    if path.suffix == ".py":
        run([*ruff(root, "check", "--fix", "--quiet", "--exit-zero"), relative], root)
        if ruff_formats(root):
            run(["ruff", "format", "--quiet", relative], root)
    # MATLAB: MISS_HIT's style fixer, under the repo's own config.
    elif path.suffix == ".m" and (root / "miss_hit.cfg").exists():
        run(["mh_style", "--fix", relative], root)

    return path.read_bytes() != before


# --------------------------------------------------------------------------
# Collecting and sorting findings
# --------------------------------------------------------------------------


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

    outputs.append(run(["codespell", str(relative)], root))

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
