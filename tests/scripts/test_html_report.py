"""Tests for scripts/test_report.py, the HTML report of MATLAB test and coverage results."""

import json
import os
import runpy
import subprocess
import sys
from pathlib import Path
from types import ModuleType

import pytest

# A JUnit file with one test of each status, a failure whose text could close a <script> tag, a test
# with two status elements (the first one wins) and a suite with no time.
JUNIT = """<?xml version="1.0" encoding="UTF-8"?>
<testsuites>
  <testsuite name="SkewTest" time="0.5">
    <testcase name="passes" time="0.1"/>
    <testcase name="fails" time="0.2"><failure message="bad value">Expected 1 &lt;/script&gt; got 2</failure></testcase>
    <testcase name="errors"><error message="boom"/></testcase>
    <testcase name="skips"><skipped/></testcase>
    <testcase name="both"><error/><failure message="first"/></testcase>
  </testsuite>
  <testsuite name="Empty"/>
</testsuites>
"""


def cobertura(source_dirs: list[str]) -> str:
    """A Cobertura file covering +pkg/skew.m and a class whose file exists nowhere.

    Args:
        source_dirs: the folders the file lists as sources, in order.

    Returns:
        The XML text.
    """
    sources = "".join(f"<source>{folder}</source>" for folder in source_dirs)
    return f"""<?xml version="1.0"?>
<coverage><sources>{sources}</sources>
<packages><package name="pkg"><classes>
<class name="skew" filename="+pkg/skew.m"><lines><line number="1" hits="2"/><line number="2" hits="0"/></lines></class>
<class filename="+pkg/missing.m"><lines/></class>
</classes></package></packages></coverage>
"""


def results_folder(tmp_path: Path) -> Path:
    """A results folder holding both XML files, with skew.m in the second of three listed source folders.

    Args:
        tmp_path: the test's scratch folder, which receives src/ and results/.

    Returns:
        The results folder.
    """
    source = tmp_path / "src"
    (source / "+pkg").mkdir(parents=True)
    (source / "+pkg" / "skew.m").write_text("function y = skew(x)\n    y = -x;\nend\n", encoding="utf-8")
    results = tmp_path / "results"
    results.mkdir()
    (results / "test-results.xml").write_text(JUNIT, encoding="utf-8")
    (results / "coverage.xml").write_text(cobertura([str(tmp_path / "none"), str(source), "  "]), encoding="utf-8")
    return results


def run_main(report: ModuleType, monkeypatch: pytest.MonkeyPatch, *args: str) -> list[str]:
    """Run the script's main() with these command-line arguments, the browser faked.

    Args:
        report: the loaded script.
        monkeypatch: the test's monkeypatch fixture.
        *args: the command-line arguments.

    Returns:
        The URLs main() would have opened in a browser.
    """
    opened: list[str] = []
    monkeypatch.setattr(report.webbrowser, "open", opened.append)
    monkeypatch.setattr(sys, "argv", ["test_report.py", *args])
    report.main()
    return opened


class TestParsing:
    """parse_tests and parse_coverage: what the page shows for each test and each covered file."""

    def test_each_test_gets_its_status_time_and_detail(self, report: ModuleType, tmp_path: Path) -> None:
        """Each status element maps to a status; the first one wins; a missing time is zero."""
        suites = report.parse_tests(results_folder(tmp_path) / "test-results.xml")

        cases = {case["name"]: case for case in suites[0]["cases"]}
        assert {name: case["status"] for name, case in cases.items()} == {
            "passes": "passed",
            "fails": "failed",
            "errors": "error",
            "skips": "skipped",
            "both": "failed",
        }
        assert cases["fails"]["detail"] == "bad value\nExpected 1 </script> got 2"
        assert cases["errors"]["time"] == pytest.approx(0.0)
        assert suites[1] == {"name": "Empty", "time": 0.0, "cases": []}

    def test_coverage_reads_hits_and_the_source_from_the_first_folder_that_has_it(
        self, report: ModuleType, tmp_path: Path
    ) -> None:
        """Hits per line, and the source from the first listed folder holding the file."""
        files = report.parse_coverage(results_folder(tmp_path) / "coverage.xml")

        assert files[0] == {
            "name": "skew",
            "path": "+pkg/skew.m",
            "package": "pkg",
            "hits": {1: 2, 2: 0},
            "source": ["function y = skew(x)", "    y = -x;", "end"],
        }
        # A class with no name is named by its file; a file found in no folder has no source.
        assert files[1]["name"] == "+pkg/missing.m"
        assert files[1]["source"] is None


class TestWriteReport:
    """write_report and the page file: the data and watch flag land in the page."""

    def test_the_page_holds_each_placeholder_once(self, scripts_folder: Path) -> None:
        """The page file keeps the two placeholders the script fills in."""
        # The script fills these in by name; a page that lost one would be written half empty.
        page = (scripts_folder / "test_report_page.html").read_text(encoding="utf-8")
        assert page.count("__DATA__") == 1
        assert page.count("__WATCH__") == 1

    def test_the_report_carries_the_data_safely_and_the_watch_flag(self, report: ModuleType, tmp_path: Path) -> None:
        """The page gets the data, escaped for a script tag, and the watch flag."""
        results = results_folder(tmp_path)
        output = tmp_path / "report.html"

        data = report.write_report(results, output, watch=True)

        page = output.read_text(encoding="utf-8")
        assert "__DATA__" not in page
        assert "const WATCH = true;" in page
        # A "</script>" in a failure message must not end the page's script early.
        assert "</script> got 2" not in page
        assert "<\\/script> got 2" in page
        assert data["signature"] == report.signature(results)
        data_js = (tmp_path / "report_data.js").read_text(encoding="utf-8")
        assert data_js.startswith("window.REPORT_DATA = ")

    def test_missing_result_files_leave_their_parts_empty(self, report: ModuleType, tmp_path: Path) -> None:
        """With no result files, the data is empty and the signature marks both missing."""
        data = report.build_data(tmp_path)

        assert data["tests"] is None
        assert data["coverage"] is None
        assert report.signature(tmp_path) == "-|-"


class TestWatch:
    """watch_results: rewrite on each change, ride out half-written files, stop on Ctrl+C."""

    def test_a_change_rewrites_and_a_half_written_file_is_retried(
        self, report: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """The report is rewritten on a change, retried while a file is half written, and Ctrl+C stops."""
        results = results_folder(tmp_path)
        tests_file = results / "test-results.xml"
        output = tmp_path / "report.html"

        # Count the attempts to write the report, and whether each one succeeded.
        attempts: list[str] = []
        real_write = report.write_report

        def counting_write(*args: object, **kwargs: object) -> object:
            """Call the real write_report, noting whether it raised."""
            try:
                written = real_write(*args, **kwargs)
            except Exception:
                attempts.append("raised")
                raise
            attempts.append("wrote")
            return written

        sleeps: list[int] = []

        def poll(_interval: float) -> None:
            """Change the results between polls, as a MATLAB run would, then press Ctrl+C."""
            sleeps.append(len(sleeps) + 1)
            if len(sleeps) == 2:
                # A half-written file: the next poll fails to read it.
                tests_file.write_text("<testsuites><testsuite", encoding="utf-8")
            elif len(sleeps) == 4:
                # The file finished under the half-written file's own modification time, so the
                # signature doesn't change: only a retry of the failed write picks it up.
                half_written = tests_file.stat().st_mtime_ns
                tests_file.write_text(JUNIT.replace("SkewTest", "RenamedTest"), encoding="utf-8")
                os.utime(tests_file, ns=(half_written, half_written))
            elif len(sleeps) == 5:
                raise KeyboardInterrupt

        monkeypatch.setattr(report, "write_report", counting_write)
        monkeypatch.setattr(report.time, "sleep", poll)
        report.watch_results(results, output, interval=0.0)

        # Poll 1 writes; poll 2 sees no change; polls 3 and 4 fail on the half-written file; poll 5
        # retries under an unchanged signature and writes.
        assert attempts == ["wrote", "raised", "raised", "wrote"]
        assert "RenamedTest" in output.read_text(encoding="utf-8")
        assert capsys.readouterr().out.splitlines()[-1] == "Stopped."


class TestMain:
    """main(): the command line."""

    def test_a_report_is_written_and_opened(
        self, report: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """The default run writes report.html, summarizes it and opens it with --open."""
        results = results_folder(tmp_path)

        opened = run_main(report, monkeypatch, "--results", str(results), "--open")

        assert opened == [(results / "report.html").resolve().as_uri()]
        assert "(5 tests, 3 failing)" in capsys.readouterr().out

    def test_no_results_stops_with_a_message(
        self, report: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """A results folder with neither file stops with a message."""
        with pytest.raises(SystemExit, match="No results found"):
            run_main(report, monkeypatch, "--results", str(tmp_path))

    @pytest.mark.parametrize("returncode", [0, 1])
    def test_run_runs_matlab_first_and_says_when_it_fails(
        self,
        report: ModuleType,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
        returncode: int,
    ) -> None:
        """--run runs buildtool first, says so when it fails and writes the report either way."""
        commands: list[list[str]] = []

        def fake_run(command: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
            """Record the command and report the MATLAB run's exit code."""
            commands.append(command)
            return subprocess.CompletedProcess(command, returncode)

        # MATLAB is faked: the test checks what the script asks for and how it reads the exit code.
        monkeypatch.setattr(report.subprocess, "run", fake_run)
        output = tmp_path / "out.html"
        run_main(report, monkeypatch, "--results", str(results_folder(tmp_path)), "--run", "--output", str(output))

        # One MATLAB run; the failure note only when it failed; a report either way.
        assert commands == [["matlab", "-batch", "buildtool clean test"]]
        assert ("building report anyway" in capsys.readouterr().out) == bool(returncode)
        assert output.exists()

    @pytest.mark.parametrize("open_page", [True, False])
    def test_watch_opens_a_first_report_only_when_asked(
        self, report: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, open_page: bool
    ) -> None:
        """--watch hands over to watch_results, writing and opening a first report only with --open."""
        watched: list[Path] = []
        monkeypatch.setattr(report, "watch_results", lambda results, output: watched.append(results))
        flags = ["--open"] if open_page else []

        opened = run_main(report, monkeypatch, "--results", str(tmp_path), "--watch", *flags)

        assert watched == [tmp_path]
        assert len(opened) == int(open_page)
        assert (tmp_path / "report.html").exists() == open_page

    def test_running_the_file_runs_main(
        self,
        scripts_folder: Path,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        """Running the file as a script runs main()."""
        monkeypatch.setattr(sys, "argv", ["test_report.py", "--results", str(results_folder(tmp_path))])

        runpy.run_path(str(scripts_folder / "test_report.py"), run_name="__main__")

        assert "Wrote" in capsys.readouterr().out
        assert json.loads((tmp_path / "results" / "report_data.js").read_text()[len("window.REPORT_DATA = ") : -1])
