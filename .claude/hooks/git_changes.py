"""Git questions the coding-standards hook asks: which repo, which lines, which files.

repo_root          the repo a file belongs to
current_repo       the repo the hook was started in
changed_lines      lines of a file changed since the last commit (None: all new)
staged_sources     .py and .m files staged for the commit being made
ensure_pre_commit  install the pre-commit framework's git hook if it's missing
"""

import re
import shutil
import subprocess
from pathlib import Path

from lessons_check import SOURCE_SUFFIXES


def git(root: Path, *args: str) -> subprocess.CompletedProcess[str]:
    """Run one git command in `root`; the caller checks the return code."""
    return subprocess.run(
        ["git", "-C", str(root), *args], capture_output=True, text=True, encoding="utf-8", errors="replace", check=False
    )


def repo_root(path: Path) -> Path:
    """The nearest folder above `path` that holds .git (or `path`'s folder)."""
    for folder in [path.parent, *path.parents]:
        if (folder / ".git").exists():
            return folder
    return path.parent


def current_repo() -> Path:
    """The repo the current folder is in (the folder itself outside a repo)."""
    top = git(Path.cwd(), "rev-parse", "--show-toplevel")
    return Path(top.stdout.strip()) if top.returncode == 0 else Path.cwd()


def changed_lines(path: Path, root: Path) -> set[int] | None:
    """Line numbers changed since the last commit, or None for a new file.

    Staged and unstaged edits both count. A file the last commit doesn't
    have (untracked or only staged), a folder that isn't a repo, and a repo
    with no commits yet are all new.
    """
    relative = Path(path.relative_to(root)).as_posix()
    if git(root, "cat-file", "-e", f"HEAD:{relative}").returncode != 0:
        return None

    diff = git(root, "diff", "-U0", "HEAD", "--", relative)

    # Each hunk header "@@ -a,b +start,count @@" names the new lines.
    lines: set[int] = set()
    for start, count in re.findall(r"^@@ -\S+ \+(\d+)(?:,(\d+))? @@", diff.stdout, re.MULTILINE):
        first, length = int(start), int(count or "1")
        lines.update(range(first, first + length))

    return lines


def staged_sources(root: Path) -> list[Path]:
    """Absolute paths of the .py and .m files added or changed in the index."""
    names = git(root, "diff", "--cached", "--name-only", "--diff-filter=AM").stdout.splitlines()
    return [root / name for name in names if Path(name).suffix in SOURCE_SUFFIXES]


def ensure_pre_commit(root: Path) -> str:
    """Install the pre-commit framework's git hook when the repo wants one.

    Runs at session start, so a fresh clone gets commit-time checks without a
    manual step. Leaves alone a repo that routes hooks elsewhere
    (core.hooksPath, as the MATLAB repos do) or already has a hook.
    Returns a one-line note for the session, or "" when nothing was done.
    """
    wants_it = (root / ".pre-commit-config.yaml").exists()
    routed = git(root, "config", "core.hooksPath").stdout.strip()
    has_hook = (root / ".git" / "hooks" / "commit-msg").exists()
    if not wants_it or routed or has_hook:
        return ""

    if shutil.which("pre-commit") is None:
        return "note: pre-commit isn't installed, so commit-time checks are off (pip install pre-commit)"

    subprocess.run(
        ["pre-commit", "install", "--hook-type", "pre-commit", "--hook-type", "commit-msg"],
        cwd=root,
        capture_output=True,
        check=False,
    )
    return "Installed the pre-commit git hooks: commits and commit messages are now checked."
