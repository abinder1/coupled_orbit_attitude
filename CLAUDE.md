# CLAUDE.md — coupled_orbit_attitude

MATLAB simulation code and LaTeX derivations for coupled orbit-attitude
dynamics: a tethered three-body system in the Earth-Moon frame, its measurement
models, and an (iterated) EKF with consistency diagnostics. README.md and the
guides in `docs/guides/` (chiefly `toolbox.md`) are the user-facing reference;
read them before changing public behavior.

## Layout

| Path                             | Purpose                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 |
| -------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `toolbox/+coa/`                  | Production code. Namespaces `coa.frame`, `coa.orbit` (free-body accelerations), `coa.tether` (tether models), `coa.meas`, `coa.filter` (propagation and updates), `coa.shooting` (halo multiple shooting and continuation), `coa.sim`, `coa.compiled` (integrations that run as MEX when built), `coa.util`, `coa.validate` (shared input checks), `coa.figures` (the experiment figure contract: plot modes, style, palette, run folders).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             |
| `tests/unit/<package>/`          | `matlab.unittest` class tests mirroring the toolbox packages, plus `experiments/`, `reference/` (tests of the reference implementations), `support/` (tests of the test tools) and `SharedToolingTest.m` at the root.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   |
| `tests/support/`                 | Shared test code by role: input fixtures in `+testInputs/` (`testInputs.syntheticScenarioInputs`) and `+haloInputs/` (`haloInputs.padded`), tether errors in `+tetherErrors/` (`tetherErrors.turnedTether`), toy problems in `+toys/` (`@toys.foldToy`), tools such as `TestPathFixture` and `watchFigures` at the top. Must be on the path before tests load; demos may add it too.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    |
| `tests/scripts/`                 | Python tests of `scripts/html_report.py` (pytest).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| `tests/reference/`               | Independent reference implementations that tests compare against (only the fixed-scale `tetheredThreeBodyEkfPropagation`); not used by production code. Test helpers go in `tests/support/`.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            |
| `docs/derivations/`              | LaTeX derivations (`main.tex` + topic files, `.bib`s). `nomenclature.tex` is the symbol ↔ code-name ↔ units source of truth.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            |
| `docs/guides/`                   | Markdown guides: `toolbox.md`, `ephemeris_setup.md`, `pulsating_filter_math.md` and `ephemeris_halo_homotopy.md` (equation-to-code maps for `pulsating_filter.tex` and `ephemeris_halo_homotopy.tex`), `html_report.md`, `developer_setup.md`, `HOOKS.md`, `COMMIT_CHECKLIST.md`.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       |
| `docs/notes/`                    | Research notes and correspondence.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| `experiments/tether_dynamics/`   | `tetherHaloDemo.m` and `tetherSpringDamperAccelDemo.m`, standalone tether dynamics demos; their helpers in `+tetherDynamicsSupport/` (configuration and integration at the top, plots in `+plots/`, the printed comparison in `+reports/`).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             |
| `experiments/ephemeris_halo/`    | Homotopy runs `ephemerisHaloHomotopy`, `ephemerisHaloLongBaseline`; checks `haloCorrectionDemo`, `homotopySegmentDemo`, `referenceContinuityDemo`; synthetic `lunarApsidesDemo`, `circularContinuationDemo`, `pseudoArclengthDemo`; helpers in `+ephemerisHaloSupport/` (plots in `+plots/`, written reports in `+reports/`).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           |
| `experiments/tether_filter/`     | `tetherFilterDemo.m`, `tetherAccelerationComparison.m`, `tetherNoiseCalibration.m` (the filter's process-noise PSDs), and their configuration and plotting helpers in `+tetherFilterSupport/` (plots in `+plots/`, printed reports in `+reports/`).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     |
| `experiments/tether_quasi_halo/` | `tetherQuasiHaloDemo.m`: the tether started on the saved quasi-halo at a chosen epoch and spin phase, with publication figures; helpers in `+tetherQuasiHaloSupport/` (plots in `+plots/`).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             |
| `experiments/gnss_l1/`           | GNSS position noise at Earth-Moon L1 (epic in progress): `fetchGnssElements.m` saves a dated CelesTrak snapshot; `+gnssL1Support/` holds the shared values (`studySettings`), the L1 point (`l1Position`) and the receiver there (`l1Receiver`), one window of satellites, receiver and visibility (`simulateWindow`), and three packages: `+elements` loads Mice (`loadSpice`), checks element text (`splitLines`), reads snapshots (`read`) and propagates them with SGP4 to J2000 (`propagate`); `+patterns` reads the transmit patterns (`readGps`, `readGalileo` and their azimuth mean `meanPowerDb`, `forTypes`, `transmitterTypes`); `+link` decides which satellites L1 can track (`signalGeometry`, `carrierToNoise`, `trackable`) and the fix covariance (`positionCovariance`); `checkTransmitPatterns.m`, `checkVisibilityDay.m` and `checkCovarianceDay.m` draw the check figures. Needs `EMFRAME_MICE_ROOT`, `EMFRAME_LSK` and `GNSS_PATTERNS_ROOT` in the local config. |
| `data/ephemeris_halo/`           | Saved DE440 halo baseline (`.mat`) and its field and unit notes.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        |
| `data/gnss_l1/`                  | Dated CelesTrak GNSS element snapshots (`celestrak_<YYYYMMDD>/`, never edited), `teme.tf` (the SPICE frame kernel defining SGP4's TEME frame) and the GPS III SVN79 L1 directivity table.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               |
| `config/`                        | Local machine settings: `ephemeris-truth-config.example.json`, the template of the Git-ignored `ephemeris-truth-config.json` that `coa.sim.ephemerisConfigPath()` finds (DE440 files, and Mice for the GNSS study).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     |
| `scripts/`                       | `html_report.py` with its page `test_report_page.html` (HTML test report).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              |
| `external/ephem_integrator/`     | The `emframe` library (Git submodule): ephemeris truth, DE440 loading, frame maps; `setupTask` puts its `toolbox/` on the path.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         |
| `test_results/`                  | Generated XML/HTML test outputs (git-ignored).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          |
| `CHANGELOG.md`                   | Changelog (`[Unreleased]`).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             |

## Build and test

Requires MATLAB R2024a+. From the repo root:

```matlab
buildtool                 % setup -> check (Code Analyzer on toolbox/) -> test
buildtool clean test      % every test, forced fresh (README Quick start says why)
addpath toolbox tests/support                        % once per session, then:
runtests('tests/unit/sim/QuasiHaloReferenceTest.m')  % one test class directly
buildtool compile         % MEX integrations: before any long run (MATLAB Coder)
buildtool quick           % every test not tagged Slow: normal commits only
```

- `buildtool quick` skips the 24 tests tagged `Slow` (`TestTags = {'Slow'}`:
  experiment plots and reports, truth propagation, homotopy continuation, the
  sensor-subset sweep, a finite-difference Jacobian, the filter Monte Carlo run,
  the filter's integration accuracy). It is for normal commits only: a commit
  that touches code a slow test covers still runs that test, and `buildtool` and
  `./check.sh` run them all.
- Every test class shares `tests/support/TestPathFixture`
  (`SharedTestFixtures = {TestPathFixture}`), which puts every folder the tests
  use on the path for the run and restores the path after it. The class and its
  parameters load before that fixture runs, so `toolbox/` and `tests/support/`
  must already be on the path: `setupTask` adds them (with
  `experiments/tether_filter/` and `external/ephem_integrator/toolbox/`), and a
  direct `runtests` needs the `addpath` line above first.
- `coa.compiled.kernel.*` must stay code that MATLAB Coder compiles, and so must
  everything they call. After changing any of it, run `buildtool compile`, then
  the tests: `CompiledCodeTest` compares each MEX function with its source, and
  the other tests run on the MEX functions while they are current. Without a
  current build the tests check the MATLAB source.
- Before a long run (a filter demo, Monte Carlo trials, a halo homotopy, or a
  script of your own), check `coa.compiled.isCurrent()`; if it is false, run
  `buildtool compile` first (about 4 minutes; the run is then 10 to 180 times
  faster). The long experiments stop without it, through
  `coa.compiled.requireCurrent()`: call that first in any new long script. Set
  `COA_ALLOW_UNCOMPILED=1` only to run in MATLAB on purpose.
- Results go to `test_results/test-results.xml` and `test_results/coverage.xml`
  (coverage measured on `toolbox/` only). HTML report:
  `python scripts/html_report.py --open` (`--watch` for live updates, `--run` to
  run MATLAB first).
- Python tests: `python -m pytest` (needs `pytest`; `./check.sh` also needs
  `pytest-cov` and `diff-cover`).
- MATLAB may not be available in every environment (e.g. cloud sessions). If you
  cannot run tests, say so explicitly rather than implying they passed.

## Hooks and linting

- Every hook is installed and run by the pre-commit framework
  (`.pre-commit-config.yaml`). [`docs/guides/HOOKS.md`](docs/guides/HOOKS.md)
  gives the one-time setup and what each hook checks; `pre-push` runs
  `./check.sh`.
- `mh_style --fix` rewrites files, so re-stage after it runs.
- The root `miss_hit.cfg` is shared with emframe; `SharedToolingTest` keeps the
  two copies identical.
- Hooks are the only automated gate; there is no hosted CI
  ([why](docs/guides/developer_setup.md#ci-strategy-local-only)).
- Run MISS_HIT locally: `pip install miss_hit==0.9.44`, then
  `mh_style --fix <files>` and `mh_lint <files>`.

## Knowledge graph

`graphify-out/graph.json` (git-ignored) maps this repo's MATLAB functions and
classes and the calls between them, written by
[mgraph](https://github.com/abinder1/mgraph) in graphify's format. Ask it before
searching files: `graphify query "..."`, `graphify explain X`,
`graphify callers X`, `graphify path A B`.

- The `post-*` git hooks ([`HOOKS.md`](docs/guides/HOOKS.md)) rebuild it in the
  background, logging to `graphify-out/mgraph.log`. By hand: `mgraph update .`,
  or `buildtool graph` in MATLAB.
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
  `bodyRows`, and `stateLength` for the 18) rather than hand-written index
  ranges. Packed filter vectors `[x; P(:)]` go through
  `coa.filter.packStateCovariance` / `unpackStateCovariance`.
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
- Experiment figures follow one `coa.figures` contract: options with
  `plot_modes` (`"off"`/`"show"`/`"save"`/`"both"` per plot, checked by
  `coa.figures.checkModes`) and `output_folder` (`coa.figures.outputFolder`:
  `runs/<experiment>/<timestamp>`), and `coa.figures.finish` to style and write
  each figure (optional `plot_formats`/`plot_resolution` override png at 150
  dpi). Colors come from `coa.figures.palette`. Use `"off"`/`"save"` for batch
  runs.
- Keep commits focused; commit messages are short imperative summaries (e.g.
  "Extract tether-aligned frame construction").
- Ask before consequential modeling, filter-design, or scientific choices.
- **Coding standards** (Andrew, Dec 2026; abinder1/coding-standards, whose
  `LESSONS.md` is the source): load the coding-standards skill before writing
  code. pre-commit runs its hooks, pinned in `.pre-commit-config.yaml`, after
  every Claude Edit or Write and at every commit: `coding-standards` on code
  (ruff with the full coding-standards rules, mypy, MISS_HIT, codespell and
  lessons_check; findings anywhere in a checked file block (`--whole-files`):
  this repo was swept clean on Dec 17 2026), mdformat and rumdl on Markdown,
  check-json and pretty-format-json on JSON, and tex-fmt on LaTeX (80 columns,
  whole files; a formatter that rewrote a file means re-read and re-stage it).
  Its `commit-message` hook runs gitlint on every message (Chris Beams' seven
  rules), with the rules the hook carries. Change the checks in
  coding-standards, never here; its `pin-check` hook moves the pin to each new
  release.
