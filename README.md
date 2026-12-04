# coupled_orbit_attitude

Simulation code and derivations for coupled orbit-attitude dynamics.

## Layout

| Folder | Contents |
|---|---|
| `toolbox/+coa/` | Production code, in the `coa` namespace (`coa.frame.*`, `coa.orbit.*`, `coa.meas.*`, `coa.filter.*`, `coa.util.*`) |
| `tests/unit/` | Unit tests grouped by toolbox package and examples |
| `derivations/` | LaTeX derivations; equation labels (`eq:...`) are referenced in code comments |
| `examples/` | Short runnable demos |
| `.archive/` | Local legacy scripts kept for reference (git-ignored, not tracked) |

## Usage

Requires MATLAB R2024a or later. From the repository root:

```matlab
buildtool          % add the repository to the path, run Code Analyzer, run all tests
buildtool clean    % delete the XML test and coverage results
```

Test results and coverage are written to `test_results/`
(`test-results.xml` and `coverage.xml`).
The build task recursively discovers unit and regression tests in `tests/`.
To run all unit tests directly, use
`runtests('tests/unit', 'IncludeSubfolders', true)`.

### Pulsating-frame utilities

Add `toolbox/` to the MATLAB path to use `coa.frame.pulsatingFrameScales`
and the `coa.frame` rotating-to-pulsating and pulsating-to-rotating state and
acceleration maps. Their pulsating state is `[rho; u]`, where
`u = d(rho)/d(lambda)` and `d(lambda)/dt` is the instantaneous Kepler rate.
The rotating velocity and acceleration are coordinate derivatives. Frame
quantities must use consistent physical or fixed-scaled length and time units.

`coa.orbit.pulsatingTetherRadialTarget` and `coa.orbit.pulsatingTetherAccel`
provide the radial prescription and two-endpoint tether correction. The latter
accepts a free-body acceleration callback and can return fixed-time Jacobians.
`coa.orbit.pulsatingTetheredThreeBodyRhs` provides the corresponding
state-only three-body RHS in the supplied time units, with body 3 free.
`coa.orbit.ephemerisPulsatingAcceleration` adapts the `emframe` ephemeris
derivative to the same Kepler-scaled pulsating state; it additionally requires
`external/ephem_integrator/toolbox/` on the MATLAB path. Unlike these maps,
the public `emframe` pulsating state uses a velocity per physical or
fixed-scaled solver time, not per `lambda`.

The example support class `tetherFilterDemoSupport.PulsatingScenario` can
initialize and propagate ephemeris truth in pulsating coordinates with the
spring-damper tether. It uses fixed-scaled solver time, preserves the physical
reference length and rate, and performs forward/backward rendezvous at the
scenario's absolute times. The filter demo also uses this path by default for
ephemeris truth. Do not pass pulsating states directly to fixed-scale
measurement models.
After configuring DE440 as described below, a standalone truth run is:

```matlab
addpath('toolbox', 'examples', fullfile('external', 'ephem_integrator', 'toolbox'))
config = tetherFilterDemoSupport.scenarioConfig();
config.ephemeris_parameters = tetherFilterDemoSupport.Ephemeris.loadParameters( ...
    config, fullfile('examples', 'ephemeris-truth-config.json'));
initial = tetherFilterDemoSupport.PulsatingScenario.makeInitialState(config);
scenario = tetherFilterDemoSupport.PulsatingScenario.propagateScenario(initial, config);
```

`PulsatingScenario.makeInitialEstimate` also returns a pulsating covariance
and sampling factor, and `PulsatingScenario.filterDynamicsFunction` builds a
CR3BP state-and-covariance propagation RHS. Its
`PulsatingScenario.calibratedProcessNoise(config)` supplies effective
white-noise PSDs calibrated against the default four-hour DE440 mismatch with
a 55-minute averaging interval, including common-mode tether acceleration.
These PSDs approximate uncertainty, not the plotted bias or correlation;
they require reassessment for a different scenario.
The complete derivation and units are in
[`docs/pulsating_filter_math.md`](docs/pulsating_filter_math.md).
`coa.meas.pulsatingMeasurementModels` evaluates the existing sensors through
the fixed-time state map and transforms their Jacobians.

## Ephemeris-truth integration and setup

The filter demo defaults to ephemeris truth using the `emframe` library tracked
as a Git submodule at `external/ephem_integrator`. This repository pins the
exact library commit; initialize the submodule before using ephemeris truth.
Set `config.truth_model` in `examples/+tetherFilterDemoSupport/scenarioConfig.m`
to `"cr3bp"` to use CR3BP truth instead. For ephemeris truth, set
`config.ephemeris_frame` to `"fixed"` to use the previous fixed-scale
comparison; its default is `"pulsating"`. The frame selector does not affect
CR3BP-only truth.

### Truth and filter frame

The default ephemeris truth and filter use Earth–Moon barycentric pulsating
rotating coordinates: length is scaled by the instantaneous separation and
state velocity is per Kepler-scaled time. The ODE solver still uses the fixed
COA time scale. The instantaneous Kepler rate is not necessarily the actual
ephemeris-frame angular velocity. The filter evaluates CR3BP with the DE440
mass ratio, while truth retains the ephemeris dynamics; model mismatch remains.

Sensor predictions and all reported states, errors, and covariances are mapped
at each sample time to fixed-scale rotating coordinates. The velocity map
includes the separation-rate term. `scenario.truth_solution` itself remains
in the selected propagation coordinates. The default pulsating filter uses
the calibrated process-noise PSDs above; the fixed-scale comparison retains
its original PSDs, so these two defaults are not a noise-matched comparison.
The initial center-of-mass state is mapped numerically without a frame-rate
velocity correction. The initial tether spin is specified dimensionally as one
revolution per 55 minutes about the initial rotating-frame +z axis, converted
using the fixed time scale, and adjusted for the actual initial frame rate.
The spin is an initial condition, not a prescribed rate throughout propagation.

The configured truth window starts at ET 850243598.7593319 seconds
(2026-12-11 06:45:29.576 UTC). The ephemeris force model uses all 11 supported
attractors and solar 1PN. The filter remains CR3BP.

In an earlier 24-hour fixed-scale comparison with 100 Monte Carlo runs,
the ephemeris truth case was strongly inconsistent: whole-state ANEES rose
from 55.6 at the first update to 2.62e11 at the sixth (95% region approximately
16.8--19.2).
This is a specific comparison, not a validated performance guarantee. The
separate matched four-hour assessment and its limitations are documented in
[`docs/pulsating_filter_math.md`](docs/pulsating_filter_math.md).

### First clone

```powershell
git clone --recurse-submodules https://github.com/abinder1/coupled_orbit_attitude.git
Set-Location coupled_orbit_attitude
git submodule status --recursive
```

The submodule status should show commit
`a650b1e04dbee4eba23e2386b9fe9c97d3cb9953`.

### Existing checkout

From the repository root, initialize or restore the pinned submodule with:

```powershell
git submodule sync --recursive
git submodule update --init --recursive
git submodule status --recursive
```

Do not run `git pull` inside `external/ephem_integrator` to change the
dependency version. To intentionally update the pin, fetch and check out the
desired `ephem_integrator` commit in the submodule, then stage
`external/ephem_integrator` in the parent repository and commit that gitlink
change.

### Configure local DE440 data

DE440 ASCII files are not included in either repository. Copy the tracked
template and edit its two values to point to local files:

```powershell
Copy-Item .\examples\ephemeris-truth-config.example.json `
          .\examples\ephemeris-truth-config.json
```

Set `EMFRAME_DE440_HEADER` to the DE440 header file and
`EMFRAME_DE440_ASCII` to its coefficient-record file. The local
`examples/ephemeris-truth-config.json` is Git-ignored; do not commit it or the
ephemeris data. If that file does not exist, the demos read the same two names
from environment variables instead; the file wins when both are set. The COA unit tests use synthetic ephemerides and do not require
these files. The ephemeris-truth demo requires DE440 coverage of its configured
epoch and full propagation window.

### Run the filter demo

From the repository root, run:

```powershell
matlab -batch "run(fullfile('examples', 'tetherFilterDemo.m'))"
```

For a standalone comparison of free-body ephemeris and CR3BP accelerations
along the same ephemeris truth trajectory, run
`examples/tetherAccelerationComparison.m`. It propagates the demo's pulsating
truth and maps it to fixed-scale rotating coordinates before comparing. The
truth propagation retains tether
coupling, but the comparison excludes tether forces. It uses the shared scenario
configuration and DE440 setup, without running the filter or Monte Carlo trials.
CR3BP is evaluated using the DE440 Earth--Moon mass ratio, instantaneous
Earth--Moon separation, and Kepler rate `sqrt((GM_Earth + GM_Moon) / separation^3)`.
The inverse transformation includes separation and Kepler-rate derivatives.
Differences are rotating-coordinate accelerations, including frame-motion
terms, rather than gravity alone. This comparison does not change the filter's
fixed-scale CR3BP model.

## Test and coverage report

An interactive HTML report lets you browse test results and line coverage
instead of reading XML. It needs only Python 3 (standard library) on `PATH`; no
packages to install. `--run` also needs `matlab` on `PATH`.

### Quick start (recommended: live mode)

1. From the repository root, start the report in live mode:

   ```powershell
   python test_results/test_report.py --watch --open
   ```

   This opens `test_results/report.html` in your default browser and keeps
   running in the terminal. Leave it running (Ctrl+C stops it).

2. In a second terminal (or MATLAB), run the tests:

   ```powershell
   matlab -batch "buildtool clean test"
   ```

3. Watch the browser. When the run finishes the page updates itself within
   a few seconds; no refresh needed. The header shows when the results were
   written, followed by "live: updates automatically".

In VS Code you can do the same from Terminal > Run Task: **Run tests and open
report** (starts live mode and runs the tests), or **Test report (live)** and
**Run tests** separately. The tasks are defined in `.vscode/tasks.json`.

Notes:

- Plain `buildtool test` skips the run as "up to date" when nothing changed, so
  no new results are written and the page correctly stays the same. Use
  `buildtool clean test` to force a fresh run.
- In live mode an update keeps your current tab and open source file; text typed
  into the test filter box is cleared.

### Other modes

```powershell
python test_results/test_report.py              # write report.html once
python test_results/test_report.py --open       # ...and open it
python test_results/test_report.py --run --open # run buildtool test, then open
```

Without `--watch`, the page is a snapshot of the results at the time you ran the
script. Re-run the script and refresh the browser to see newer results. The
script works from any working directory. Options: `--results DIR` (folder
containing the XML files) and `--output FILE` (HTML path).

### Reading the report

- **Unit tests tab:** summary cards (tests, passed, failed/errors, skipped,
  suites, total time); one expandable section per test suite; a text filter and
  a status filter (all, passed, failed, skipped); failing suites open
  automatically with their failure messages; a "Slowest tests" table.
- **Code coverage tab:** overall line coverage and counts of covered and missed
  lines; a per-file table with coverage bars (green at 90% or more, orange at
  75% or more, red below), sortable by clicking a column header. Click a file to
  see its source with per-line hit counts: green lines were executed, red lines
  were never executed. Use "< All files" to go back.

Coverage is line-based only; MATLAB's Cobertura output has no branch data, and
only code under `toolbox/` is measured.

### Files

`test_results/test_report.py` is the only tracked file in `test_results/`.
`report.html`, `report_data.js` and the XML results are regenerated and
git-ignored. `buildtool clean` deletes only the two XML result files; the
report files remain until the next run of the script overwrites them.

## Tether initial state

`coa.orbit.tetherInitialState(com_state, length_nd, mass_2_fraction, ...
spin_rate_nd, length_dot, direction)` constructs the rotating-frame state
`[p1; p2; v1; v2]` from a center-of-mass state. The direction is a unit vector
from the center of mass toward body 1 and is used without normalization. The
spin is inertial about +z; the nondimensional frame rotates about +z at rate 1.
See the function help for the input conventions.

`coa.orbit.tetherFrame(relative_position, relative_velocity)` constructs a
right-handed tether-aligned orientation using relative vectors in the same
coordinate frame. Its rows are the frame axes; it does not transform velocities
or covariances or add rotating-frame transport terms.

## Measurement models

The `coa.meas` package models measurements for the 18-element Cartesian state
`[r1; r2; r3; v1; v2; v3]`, in the same frame and nondimensional units used
by the dynamics. `coa.meas.measurementModels(state, mask)` returns the selected
predicted measurements; optional second and third outputs are
the state Jacobian and measurement-noise covariance, respectively. The
Jacobian is evaluated only when requested. Noise covariances are needed and
validated only when the third output is requested.

Each bit in the integer `mask` selects one group (group 1 is bit 0):

| Group | Mask bit | Measurement rows |
|---|---:|---|
| 1 | `2^0` | Ground angles for bodies 1-3 (6) |
| 2 | `2^1` | Relative camera and star-tracker angles (4) |
| 3 | `2^2` | Tether angular size (1) |
| 4 | `2^3` | DSN ranges for bodies 1-3 (3) |
| 5 | `2^4` | DSN range rates for bodies 1-3 (3) |
| 6 | `2^5` | Crosslink ranges, `r2-r3` then `r2-r1` (2) |
| 7 | `2^6` | Crosslink range rates, `r2-r3` then `r2-r1` (2) |
| 8 | `2^7` | Lunar PN&T/GNSS position for bodies 1-3 (9) |

Selected groups are stacked in ascending group order; rows within each group
follow the order above and the corresponding function documentation. A zero
mask returns no measurement rows. The mask must be a nonnegative integer.
The third output is block diagonal across
selected rows/groups; covariance fields are required only for selected groups
and must be finite, real, symmetric, positive definite matrices of the
documented size.

`[groups, angle_rows] = coa.meas.measurementGroups(mask)` returns the selected
group names, group indices, and stacked row indices, plus the angular rows to
wrap during an EKF update. It uses the same group order as `measurementModels`.

`coa.meas.measurementCovariances(length_scale, speed_scale)` supplies nominal
measurement-noise covariances using characteristic scales in km and km/s.
Both scales must be finite and positive. These covariances describe sample
noise, not sensor bias or drift. The sensor table in
`derivations/ekf_equations.tex` lists every implemented sensor by group and
mask bit, with these nominal noise values.

## Filter update

`coa.filter.ekfUpdate(prior_state, prior_covariance, observation, measurement_model, angle_rows, max_iterations)`
applies a Joseph-form EKF measurement update to a prior estimate. The optional
`max_iterations` (default 1) relinearizes the model about the latest iterate for
an iterated EKF, with early exit on a small Mahalanobis step. It is
deterministic and takes an *observation*, not truth, so the same function serves
simulated and real data; simulated observations (and their random numbers) are
generated by the caller. `measurement_model` is a handle returning
`[h, H, R]` for a state, for example
`@(x) coa.meas.measurementModels(x, mask, covs)`. `angle_rows` lists the
angular measurement rows to wrap to `[-pi, pi)`.

Besides the posterior state and covariance, an `info` struct returns the
innovation, innovation covariance, gain, and post-fit residual and its
covariance. See `help coa.filter.ekfUpdate` for the full contract, and
`derivations/ekf_health_diagnostics.tex` for the mathematical background.

`coa.filter.computeNees(errors, covariances, blocks)` computes normalized
estimation error squared for each trial, update, and caller-defined state
block. Errors have shape `[run, update, state]`; covariances have shape
`[state, state, update, run]` and use each trial's own covariance. Each block
is a struct with a `rows` vector of state indices. Selected covariance blocks
must be nonsingular.

`coa.filter.meanChiSquareBounds(run_count, dof, confidence)` returns two-sided
acceptance bounds for the mean of independent chi-square statistics, such as
ANEES. Degrees of freedom may be supplied as a scalar or matrix.

Run `examples/tetherFilterDemo.m` in MATLAB for an example that propagates the
tethered three-body estimate and covariance for four hours, applying six noisy
measurement updates, with the last update 30 minutes before the end. The
iterated EKF uses Joseph-form covariance updates and all eight implemented
measurement groups. The script holds the high-level workflow; its configuration,
scenario, filter, Monte Carlo, analysis, and plotting helpers are grouped in
`examples/+tetherFilterDemoSupport`.

The demo displays the truth trajectories of the three bodies, alongside the
payload-to-catch range and inbound speed. The prediction history creates one
figure per body, with absolute componentwise position and velocity errors and
shaded regions below the positive 3-sigma bounds on logarithmic y-axes. Exact
zero values cannot appear on a logarithmic axis. The range plot marks
measurement times, the RMSE plot uses logarithmic y-axes, and relative-state
corner plots show velocity uncertainty in m/s.

Each plot is controlled by `config.plot_modes` in
`examples/+tetherFilterDemoSupport/demoConfig.m`
(`prediction_history`, `trajectory`, `anees`, `rmse`, `innovations`, `residuals`, `corner`,
`relative_corner`). Set a plot to `"off"` to skip it (including its data
preparation), `"save"` to export it to `config.plot_output_folder` as
`config.plot_file_format` at `config.plot_resolution` dpi and close it, or
`"show"` to display it. For batch or parallel runs, set every mode to `"off"`
or `"save"`.

Run `examples/tetherFilterComparison.m` for a matched four-hour assessment
of fixed-scale and pulsating filters against ephemeris truth, and a CR3BP
truth/filter control. It uses the same physical initial state and covariance,
measurement schedule, paired random draws, DE440 mass ratio, and all four
calibrated process-noise channels. The CR3BP initial velocities account for
the different initial frame rates; its trajectory need not rendezvous.
The two ephemeris filters are different CR3BP approximations, not merely
coordinate transformations of the same model. The script reports per-update
ANEES, individual NEES ranges, and free-body acceleration mismatch; it saves
the full per-run NEES and other results under `runs/tetherFilterComparison/`.
Truth is deterministic and does not sample the assumed process noise, so
chi-square bounds are only approximate diagnostics. The existing 24-hour
result above is not directly comparable to this four-hour configuration.

## Developer setup (Windows)

Quick steps to get the repository ready for development and automated checks.

1. Install local git hooks (PowerShell):

```powershell
pwsh scripts/install_git_hooks.ps1
```

2. Install `pre-commit` for formatter + linter hooks:

```powershell
py -m pip install --user pre-commit
py -m pre_commit run --all-files
```

The MATLAB pre-commit pipeline is defined in `.pre-commit-config.yaml` and uses:
- `mh_style --fix` (auto-format/style fixes)
- `mh_lint` (lint/static analysis)

Project defaults for MISS_HIT are in `miss_hit.cfg`.

The test/coverage report (`test_results/test_report.py`) needs Python 3 on
`PATH` (already required above for `pre-commit`) and no additional packages.
Its `--run` option also needs `matlab` on `PATH`.

3. Run MATLAB build checks locally (same commands used by hook tasks):

```powershell
pwsh -Command "matlab -batch \"buildtool('check')\""
```

4. Run full tests (same as pre-push):

```powershell
pwsh -Command "matlab -batch \"buildtool('test')\""
```

5. See repository developer docs and checklist:

- `docs/HOOKS.md` — hook behavior and installer notes (Windows specifics)
- `docs/COMMIT_CHECKLIST.md` — concise commit/push checklist (Windows-focused)

CI strategy (local-only)

This repository uses local hooks (`.githooks/pre-commit` and `.githooks/pre-push`) for automated checks on your machine. This avoids hosted runner costs and MATLAB licensing issues.

If in future you want remote PR gating or cross-release testing, use a self-hosted runner with an activated MATLAB license or re-add a workflow and provide a license secret.

If you need to bypass hooks for a one-off commit or push, use `--no-verify` with `git commit` or `git push`.

## Conventions

- Every implemented equation carries a `\label{eq:...}` in `derivations/` and an
  `% IMPL:` comment pointing to its code; the code cites the label back.
  `grep -r "eq:name"` finds the equation, its implementation, and its tests.
- Symbols and their code names are defined in `derivations/nomenclature.tex`.
- Promote exploratory code into `toolbox/` only with tests.
