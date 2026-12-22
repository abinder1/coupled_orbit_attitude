"""Build an interactive HTML report from MATLAB test and coverage results.

Reads the JUnit test results and Cobertura coverage produced by
``buildtool test`` and writes one self-contained HTML file (no network or
third-party packages needed). The page it fills in is
``test_report_page.html``, beside this script.

Usage (from the project root):
    python scripts/test_report.py                 # write report.html
    python scripts/test_report.py --open          # ...and open it
    python scripts/test_report.py --run --open    # run buildtool clean test first
    python scripts/test_report.py --watch --open  # live: the page updates
                                                       # after every test run
"""

import argparse
import json
import subprocess
import sys
import time
import webbrowser

# The XML read here is expected to be this machine's own buildtool output (the
# default --results folder), not a file from an outside source. On that basis
# the standard-library parser stays, so the report keeps needing no third-party
# packages (hence the S405 and S314 exemptions).
import xml.etree.ElementTree as ET  # noqa: S405
from datetime import datetime
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

# The report page: HTML, CSS and JavaScript with __DATA__ and __WATCH__ placeholders.
PAGE_FILE = HERE / "test_report_page.html"

# The files buildtool test writes to the results folder.
TESTS_FILE = "test-results.xml"
COVERAGE_FILE = "coverage.xml"
RESULT_FILES = (TESTS_FILE, COVERAGE_FILE)

# How the page shows when the report was generated and when the tests ran.
TIMESTAMP_FORMAT = "%Y-%m-%d %H:%M:%S"


def parse_tests(path: Path) -> list[dict[str, Any]]:
    """Read every suite and test from a JUnit results file.

    Args:
        path: the JUnit XML file buildtool wrote.

    Returns:
        One dict per suite (name, time in seconds, cases), each case a dict of
        name, status ("passed", "failed", "error" or "skipped"), time in
        seconds and the failure detail ("" when it passed).
    """
    suites = []
    for suite in ET.parse(path).getroot().iter("testsuite"):  # noqa: S314
        cases = []
        for case in suite.findall("testcase"):
            # JUnit marks a test that did not pass with one child element; a test
            # with none of them passed. The first one found sets the status.
            status, detail = "passed", ""
            for kind, label in (("failure", "failed"), ("error", "error"), ("skipped", "skipped")):
                node = case.find(kind)
                if node is not None:
                    status = label
                    detail = (node.get("message") or "") + "\n" + (node.text or "")
                    break

            cases.append(
                {
                    "name": case.get("name", ""),
                    "status": status,
                    "time": float(case.get("time") or 0),
                    "detail": detail.strip(),
                }
            )
        suites.append({"name": suite.get("name", ""), "time": float(suite.get("time") or 0), "cases": cases})
    return suites


def read_source(path: Path) -> list[str] | None:
    """Read a source file's lines for the page's coverage view.

    Args:
        path: the source file.

    Returns:
        Its lines, or None when the file can't be read.
    """
    try:
        return path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return None


def parse_coverage(path: Path) -> list[dict[str, Any]]:
    """Read per-file line coverage from a Cobertura file, with each file's source.

    Args:
        path: the Cobertura XML file buildtool wrote.

    Returns:
        One dict per covered file: name, path (relative to its source folder),
        package, hits (line number -> times run) and source (its lines, or
        None when no listed source folder has it).
    """
    root = ET.parse(path).getroot()  # noqa: S314

    # Cobertura lists the folders its file names are relative to.
    source_dirs = [Path(s.text.strip()) for s in root.iter("source") if s.text and s.text.strip()]
    files = []
    for package in root.iter("package"):
        for cls in package.iter("class"):
            relative = cls.get("filename", "")

            # Executable line number -> how many times the tests ran it.
            hits = {int(line.attrib["number"]): int(line.attrib["hits"]) for line in cls.iter("line")}

            # The page shows the source beside its coverage: take the file from
            # the first listed folder that has it (None when none does).
            source = None
            for directory in source_dirs:
                source = read_source(directory / relative)
                if source is not None:
                    break

            files.append(
                {
                    "name": cls.get("name", relative),
                    "path": relative,
                    "package": package.get("name", ""),
                    "hits": hits,
                    "source": source,
                }
            )
    return files


def build_data(results_dir: Path) -> dict[str, Any]:
    """Gather what the page shows from the result files that exist.

    Args:
        results_dir: the folder holding test-results.xml and coverage.xml.

    Returns:
        The page data: generated time, tests and coverage (None when their
        file is missing) and tests_timestamp when the test file exists.
    """
    tests_path = results_dir / TESTS_FILE
    coverage_path = results_dir / COVERAGE_FILE
    data: dict[str, Any] = {"generated": datetime.now().strftime(TIMESTAMP_FORMAT), "tests": None, "coverage": None}
    if tests_path.exists():
        data["tests"] = parse_tests(tests_path)
        data["tests_timestamp"] = datetime.fromtimestamp(tests_path.stat().st_mtime).strftime(TIMESTAMP_FORMAT)
    if coverage_path.exists():
        data["coverage"] = parse_coverage(coverage_path)
    return data


def signature(results_dir: Path) -> str:
    """Identify the current results by file modification times.

    Args:
        results_dir: the folder holding the result files.

    Returns:
        Each result file's modification time in nanoseconds ("-" when it is
        missing), joined by "|".
    """
    parts = []
    for name in RESULT_FILES:
        path = results_dir / name
        parts.append(f"{path.stat().st_mtime_ns}" if path.exists() else "-")
    return "|".join(parts)


def write_report(results_dir: Path, output: Path, *, watch: bool = False) -> dict[str, Any]:
    """Write the report page and the data file the open page reloads.

    Args:
        results_dir: the folder holding the result files.
        output: the HTML file to write; report_data.js goes beside it.
        watch: whether the page should reload its data as results change.

    Returns:
        The page data, with its signature.
    """
    data = build_data(results_dir)
    data["signature"] = signature(results_dir)
    payload = json.dumps(data).replace("</", "<\\/")
    page = PAGE_FILE.read_text(encoding="utf-8").replace("__WATCH__", "true" if watch else "false")
    output.write_text(page.replace("__DATA__", payload), encoding="utf-8")
    # The open page reloads this file to pick up new results in watch mode.
    output.with_name("report_data.js").write_text("window.REPORT_DATA = " + payload + ";", encoding="utf-8")
    return data


def summarize(data: dict[str, Any], output: Path) -> None:
    """Print one line saying where the report went and how many tests failed.

    Args:
        data: the page data write_report returned.
        output: the HTML file written.
    """
    tests = [c for s in data["tests"] or [] for c in s["cases"]]
    failed = sum(c["status"] in ("failed", "error") for c in tests)
    print(f"{datetime.now():%H:%M:%S} Wrote {output} ({len(tests)} tests, {failed} failing)", flush=True)


def watch_results(results_dir: Path, output: Path, *, interval: float = 1.0) -> None:
    """Regenerate the report whenever the result files change, until Ctrl+C.

    Args:
        results_dir: the folder holding the result files.
        output: the HTML file to write.
        interval: seconds between checks of the result files.
    """
    last = None
    print(f"Watching {results_dir} (Ctrl+C to stop)...", flush=True)
    try:
        while True:
            current = signature(results_dir)
            if current != last:
                try:
                    summarize(write_report(results_dir, output, watch=True), output)
                    last = current
                except (ET.ParseError, OSError):
                    pass  # files are mid-write; retry on the next poll
            time.sleep(interval)
    except KeyboardInterrupt:
        print("Stopped.")


def main() -> None:
    """Parse the command line, then write, watch or open the report."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--results", type=Path, default=ROOT / "test_results", help="folder with test-results.xml and coverage.xml"
    )
    parser.add_argument("--output", type=Path, help="HTML file to write (default: <results>/report.html)")
    parser.add_argument("--run", action="store_true", help="run 'buildtool clean test' in MATLAB first")
    parser.add_argument("--open", action="store_true", help="open the report in the default browser")
    parser.add_argument(
        "--watch",
        action="store_true",
        help="keep running; the open page updates itself whenever new results are written",
    )
    args = parser.parse_args()

    if args.run:
        completed = subprocess.run(["matlab", "-batch", "buildtool clean test"], cwd=ROOT)
        if completed.returncode != 0:
            print("buildtool reported failures; building report anyway.")

    output = args.output or args.results / "report.html"
    if args.watch:
        # The page can show a placeholder until the first results arrive.
        if args.open:
            write_report(args.results, output, watch=True)
            webbrowser.open(output.resolve().as_uri())
        watch_results(args.results, output)
        return

    if not any((args.results / name).exists() for name in RESULT_FILES):
        sys.exit(f"No results found in {args.results}. Run buildtool clean test or use --run.")
    summarize(write_report(args.results, output), output)
    if args.open:
        webbrowser.open(output.resolve().as_uri())


if __name__ == "__main__":
    main()
