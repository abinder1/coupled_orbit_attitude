"""Checks for the ponytail lessons that standard linters don't cover.

Ruff, MISS_HIT and mypy already catch most of the lessons deterministically.
This module adds the few they can't express:

    Lesson 2   a long Python function, or a MATLAB file, with almost no comments
    Lesson 3   more than one blank line in a row inside MATLAB code
    Lesson 11  a source file longer than MAX_FILE_LINES
    Lesson 12  a folder holding more than MAX_FOLDER_FILES source files

Each problem is a `Finding`. `check_file` returns the findings for one file;
the command line prints them and exits 1 when there are any.

Usage:
    python standards/lessons_check.py FILE [FILE ...]
"""

import ast
import sys
from pathlib import Path
from typing import NamedTuple

# Thresholds. Each one is the line the lesson draws, not a style preference.
MAX_FILE_LINES = 300  # lesson 11: split a file past this
MAX_FOLDER_FILES = 12  # lesson 12: add subfolders past this
MIN_UNCOMMENTED_BODY = 15  # lesson 2: a function body this long needs a comment
MIN_MATLAB_CODE_LINES = 30  # lesson 2: MATLAB files shorter than this are exempt
MIN_MATLAB_COMMENT_SHARE = 0.08  # lesson 2: at least 8% of a MATLAB file's lines

SOURCE_SUFFIXES = {".py", ".m"}


class Finding(NamedTuple):
    """One broken lesson: where it is and what to do about it."""

    path: str
    line: int
    lesson: int
    message: str

    def __str__(self) -> str:
        return f"{self.path}:{self.line}: lesson {self.lesson}: {self.message}"


# --------------------------------------------------------------------------
# Whole-file and folder checks (any language)
# --------------------------------------------------------------------------


def check_length(path: Path, lines: list[str]) -> list[Finding]:
    """Lesson 11: a file past MAX_FILE_LINES probably does more than one job."""
    if len(lines) <= MAX_FILE_LINES:
        return []

    message = f"{len(lines)} lines (limit {MAX_FILE_LINES}); split it by job"
    return [Finding(str(path), 1, 11, message)]


def check_folder(path: Path) -> list[Finding]:
    """Lesson 12: a folder crowded with source files needs subfolders."""
    siblings = [p for p in path.parent.iterdir() if p.is_file() and p.suffix in SOURCE_SUFFIXES]
    if len(siblings) <= MAX_FOLDER_FILES:
        return []

    message = (
        f"its folder holds {len(siblings)} source files (limit {MAX_FOLDER_FILES}); group them into subfolders by role"
    )
    return [Finding(str(path), 1, 12, message)]


# --------------------------------------------------------------------------
# Python checks
# --------------------------------------------------------------------------


def check_python_comments(path: Path, text: str) -> list[Finding]:
    """Lesson 2: a long Python function needs at least one comment inside it.

    The docstring doesn't count: it says what the function does, while
    comments walk a reader through how. Blank lines don't count either.
    """
    try:
        tree = ast.parse(text)
    except SyntaxError:
        return []  # ruff reports the syntax error itself

    lines = text.splitlines()
    findings = []

    for node in ast.walk(tree):
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue

        # The body starts after the docstring, if there is one.
        first = node.body[0]
        has_docstring = (
            isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str)
        )
        start = first.end_lineno if has_docstring else node.lineno
        body = [line.strip() for line in lines[start : node.end_lineno]]

        code = [line for line in body if line and not line.startswith("#")]
        comments = [line for line in body if line.startswith("#")]

        if len(code) >= MIN_UNCOMMENTED_BODY and not comments:
            message = f"{node.name}() has {len(code)} lines of code and no comments; say what each block does and why"
            findings.append(Finding(str(path), node.lineno, 2, message))

    return findings


# --------------------------------------------------------------------------
# MATLAB checks
# --------------------------------------------------------------------------


def check_matlab_comments(path: Path, lines: list[str]) -> list[Finding]:
    """Lesson 2: a MATLAB file of real length needs a share of comment lines."""
    stripped = [line.strip() for line in lines if line.strip()]
    comments = [line for line in stripped if line.startswith("%")]
    code_lines = len(stripped) - len(comments)

    if code_lines < MIN_MATLAB_CODE_LINES:
        return []

    share = len(comments) / len(stripped)
    if share >= MIN_MATLAB_COMMENT_SHARE:
        return []

    message = f"only {share:.0%} of lines are comments (at least {MIN_MATLAB_COMMENT_SHARE:.0%}); explain each block"
    return [Finding(str(path), 1, 2, message)]


def check_matlab_blank_runs(path: Path, lines: list[str]) -> list[Finding]:
    """Lesson 3: one blank line separates blocks; two in a row is noise."""
    findings = []

    for number in range(1, len(lines)):
        if not lines[number].strip() and not lines[number - 1].strip():
            message = "two blank lines in a row; keep one"
            findings.append(Finding(str(path), number + 1, 3, message))

    return findings


# --------------------------------------------------------------------------
# Entry points
# --------------------------------------------------------------------------


def check_file(path: Path) -> list[Finding]:
    """Return every lesson this file breaks. Non-source files return none."""
    if path.suffix not in SOURCE_SUFFIXES:
        return []

    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    findings = check_length(path, lines) + check_folder(path)

    if path.suffix == ".py":
        findings += check_python_comments(path, text)
    else:
        findings += check_matlab_comments(path, lines)
        findings += check_matlab_blank_runs(path, lines)

    return findings


def main(argv: list[str]) -> int:
    """Check each file named on the command line; exit 1 if any lesson broke."""
    findings = [f for name in argv for f in check_file(Path(name))]

    for finding in findings:
        print(finding)

    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
