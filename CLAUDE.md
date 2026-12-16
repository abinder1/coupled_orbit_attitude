# CLAUDE.md — coupled_orbit_attitude

MATLAB simulation code and LaTeX derivations for coupled orbit-attitude
dynamics: a tethered three-body system in the CR3BP, its measurement models, and
an (iterated) EKF with consistency diagnostics. README.md and the guides in
`docs/guides/` (chiefly `toolbox.md`) are the user-facing reference; read them
before changing public behavior.

## Layout

| Path                             | Purpose                                                                                                                                                                                                                                                                                                              |
| -------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `toolbox/+coa/`                  | Production code. Namespaces `coa.frame`, `coa.orbit` (free-body accelerations), `coa.tether` (tether models), `coa.meas`, `coa.filter` (propagation and updates), `coa.sim`, `coa.util`.                                                                                                                             |
| `tests/unit/<package>/`          | `matlab.unittest` class tests mirroring the toolbox packages (plus `experiments/`).                                                                                                                                                                                                                                  |
| `tests/support/`                 | Shared test fixtures (e.g. `syntheticScenarioInputs`); tests add it to the path.                                                                                                                                                                                                                                     |
| `tests/reference/`               | Independent reference implementations that tests compare against (e.g. the fixed-scale `tetheredThreeBodyEkfPropagation`); not used by production code.                                                                                                                                                              |
| `docs/derivations/`              | LaTeX derivations (`main.tex` + topic files, `.bib`s). `nomenclature.tex` is the symbol ↔ code-name ↔ units source of truth.                                                                                                                                                                                         |
| `docs/guides/`                   | Markdown guides: `toolbox.md`, `ephemeris_setup.md`, `pulsating_filter_math.md` and `ephemeris_halo_homotopy.md` (equation-to-code maps for `pulsating_filter.tex` and `ephemeris_halo_homotopy.tex`), `test_report.md`, `developer_setup.md`, `HOOKS.md`, `COMMIT_CHECKLIST.md`.                                    |
| `docs/notes/`                    | Research notes and correspondence.                                                                                                                                                                                                                                                                                   |
| `experiments/tether_dynamics/`   | `tetherHaloDemo.m` and `tetherSpringDamperAccelDemo.m`, standalone tether dynamics demos.                                                                                                                                                                                                                            |
| `experiments/ephemeris_halo/`    | Halo correction, lunar apsides, homotopy segment and continuation demos, with shared helpers in `+ephemerisHaloSupport/`.                                                                                                                                                                                            |
| `experiments/tether_filter/`     | `tetherFilterDemo.m`, `tetherAccelerationComparison.m`, and their configuration and plotting helpers in `+tetherFilterDemoSupport/`.                                                                                                                                                                                 |
| `experiments/tether_quasi_halo/` | `tetherQuasiHaloDemo.m`: the tether started on the saved quasi-halo at a chosen epoch and spin phase, with publication figures; helpers in `+tetherQuasiHaloSupport/`.                                                                                                                                               |
| `experiments/kalman_bucy/`       | `kalmanBucyDemo.m`: extended Kalman-Bucy filter (robust form, `coa.filter.kalmanBucyFilter`) with continuous position measurements in the classical CR3BP, transient method comparison and Monte Carlo; `kalmanBucyGpsCases.m`: the same with L1 GPS/lunar-PNT position-fix noise; helpers in `+kalmanBucySupport/`. |
| `data/ephemeris_halo/`           | Saved DE440 halo baseline (`.mat`) and its field and unit notes.                                                                                                                                                                                                                                                     |
| `scripts/`                       | Git-hook installers, and `test_report.py` with its page `test_report_page.html` (HTML test report). `miss_hit.cfg` is shared with emframe; `SharedToolingTest` keeps the two copies identical.                                                                                                                       |
| `test_results/`                  | Generated XML/HTML test outputs (git-ignored).                                                                                                                                                                                                                                                                       |
| `CHANGELOG.md`                   | Changelog (`[Unreleased]`).                                                                                                                                                                                                                                                                                          |

## Build and test

Requires MATLAB R2024a+. From the repo root:

```matlab
buildtool                 % setup -> check (Code Analyzer on toolbox/) -> test
buildtool clean test      % force a fresh run (plain `buildtool test` may be skipped as up to date)
runtests('tests/unit/sim/QuasiHaloReferenceTest.m')  % one test class directly
```

- `setupTask` adds `toolbox/`, `experiments/tether_filter/` and
  `external/ephem_integrator/toolbox/` to the path; tests add any other folder
  they need. Many tests rely on that setup, so run the full suite through
  `buildtool`: a bare `runtests('tests/unit', 'IncludeSubfolders', true)` errors
  in about 150 tests on missing paths. A single class that adds its own paths
  can run directly.
- Results go to `test_results/test-results.xml` and `coverage.xml` (coverage
  measured on `toolbox/` only). HTML report:
  `python scripts/test_report.py --open` (`--watch` for live updates, `--run` to
  run MATLAB first).
- MATLAB may not be available in every environment (e.g. cloud sessions). If you
  cannot run tests, say so explicitly rather than implying they passed.

## Hooks and linting

- `pre-commit` (via `.githooks/`, installed with
  `scripts/install_git_hooks.{sh,ps1}`): end-of-file / trailing-whitespace /
  YAML checks, then the coding-standards hooks, MISS_HIT `mh_style --fix`,
  `mh_lint` and `mh_metric` included. `mh_style --fix` rewrites files, so
  re-stage after it runs.
- `pre-push`: `./check.sh` (every hook on every file, then
  `buildtool clean test` where MATLAB is installed).
- No hosted CI (MATLAB licensing); hooks are the only automated gate.
- Run MISS_HIT locally: `pip install miss_hit==0.9.44`, then
  `mh_style --fix <files>` and `mh_lint <files>`.

## Knowledge graph

`graphify-out/graph.json` (git-ignored) maps this repo's MATLAB functions and
classes and the calls between them, written by
[mgraph](https://github.com/abinder1/mgraph) in graphify's format. Ask it before
searching files: `graphify query "..."`, `graphify explain X`,
`graphify callers X`, `graphify path A B`.

- The git hooks rebuild it in the background after each commit, merge, checkout
  and rewrite (`mgraph update --background .`, output in
  `graphify-out/mgraph.log`). Those hook types need a one-time
  `pre-commit install --hook-type post-commit --hook-type post-merge --hook-type post-checkout --hook-type post-rewrite`.
  By hand: `mgraph update .`, or `buildtool graph` in MATLAB.
- Never run `graphify update`, `watch`, `hook install` or `claude install` here.
  graphify has no MATLAB extractor, so they wipe the graph's MATLAB; the
  `mgraph guard` Claude Code hook blocks them.

## Code conventions

- `miss_hit.cfg`: 88-char lines, 4-space indent. Functions/scripts/methods
  `lowerCamelCase`, classes `PascalCase`, **parameters and attributes
  `snake_case`** (e.g. `length_dot`, `accel_fn`).
- Every source and test file starts with `% Copyright (c) 2026 Andrew Binder`.
- Function help: `NAME One-line summary.` followed by usage lines written with
  the fully qualified name (`coa.tether.springDamperAccel(...)`), inputs/outputs
  with sizes and units, and a pointer to the derivation section implemented.
- Validate inputs with `arguments` blocks (or `validateattributes`).
- Compute Jacobians/extra outputs only when requested (`if nargout > 1`).
- State conventions: nondimensional CR3BP rotating frame (rotates about +z at
  rate 1); measurement models use the 18-element state
  `[r1; r2; r3; v1; v2; v3]`; tether helpers use `[p1; p2; v1; v2]` or per-body
  `[p; v]`. All follow positions-then-velocities, body-major: use
  `coa.util.splitState` / `joinState` (and `positionRows` / `velocityRows` /
  `bodyRows`) rather than hand-written index ranges. Packed filter vectors
  `[x; P(:)]` go through `coa.filter.packStateCovariance` /
  `unpackStateCovariance`.
- Filter code is observation-driven and deterministic: random draws for
  simulated measurements belong to the caller (demos, Monte Carlo), not to
  `coa.filter.*`.

## Derivation ↔ code traceability

- Each implemented equation has `\label{eq:...}` in `docs/derivations/` and an
  `% IMPL: toolbox/...` comment beneath it; the code and its tests cite the
  label back (e.g. `% Tests for coa.util.skew (eq:skew)`). `grep -r "eq:name"`
  should find the equation, implementation, and tests.
- When adding or changing an implemented equation, update all three, and add any
  new symbols to `docs/derivations/nomenclature.tex`.

## Workflow expectations

- New toolbox functionality needs tests in the matching `tests/unit/<package>/`
  folder. Promote exploratory code into `toolbox/` only with tests.
- When behavior changes, update README.md or the relevant guide, the experiment,
  and the `[Unreleased]` section of `CHANGELOG.md` (see
  `docs/guides/COMMIT_CHECKLIST.md`).
- `experiments/tether_filter/tetherFilterDemo.m` is configured through
  `options.plot_modes` (`demoOptions`) (`"off"`/`"save"`/`"show"` per plot); use
  `"off"`/`"save"` for batch runs.
- Keep commits focused; commit messages are short imperative summaries (e.g.
  "Extract tether-aligned frame construction").
- Ask before consequential modeling, filter-design, or scientific choices.
- **Coding standards** (Andrew, Dec 2026; abinder1/coding-standards, whose
  `LESSONS.md` is the source): load the coding-standards skill before writing
  code. pre-commit runs its hooks, pinned in `.pre-commit-config.yaml`, after
  every Claude Edit or Write and at every commit: `coding-standards` on code
  (ruff with the full coding-standards rules, mypy, MISS_HIT, codespell and
  lessons_check; findings on changed lines block, older ones don't), mdformat
  and rumdl on Markdown, check-json and pretty-format-json on JSON, and tex-fmt
  on LaTeX (80 columns, whole files; a formatter that rewrote a file means
  re-read and re-stage it). Its `commit-message` hook runs gitlint on every
  message (Chris Beams' seven rules), with the rules the hook carries. Change
  the checks in coding-standards, never here; its `pin-check` hook moves the pin
  to each new release.
