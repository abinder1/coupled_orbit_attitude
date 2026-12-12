# Toolbox guide

How to use the `coa` packages and run the tether filter demo. Run the snippets
from the repository root. `help <function>` gives each function's full contract.

## Pulsating-frame utilities

The rotating-to-pulsating and pulsating-to-rotating state and acceleration maps,
and the Earth-Moon separation, are in `emframe.orbit` (`rotatingToPulsating`,
`pulsatingToRotating`, `*Acceleration`, `earthMoonSeparation`).
`coa.frame.pulsatingFrameScales` adds the Kepler time scale the filter's CR3BP
model uses; `coa.frame.scales(time, parameters)` evaluates it at a solver time,
with the mass ratio `mu`; and `coa.frame.pulsatingThreeBodyJacobian` maps the
18-element pulsating state. The pulsating state is `[rho; v]`, where
`v = d(rho)/dt` in the integrator's time unit (`d(rho)/d(tau)` in solver units),
the same convention as `emframe.dynamics.pulsatingRotating`. The rotating
velocity and acceleration are coordinate derivatives. Frame quantities must use
consistent physical or fixed-scaled length and time units.

## Halo multiple shooting

`coa.frame.lunarApsides(parameters, time_window)` finds lunar perigee and apogee
epochs within the inclusive solver-time window. Its half-day scan uses the
prepared ephemeris time scale; unscaled ephemerides use ET seconds. The
[synthetic apsides demo](../../experiments/ephemeris_halo/lunarApsidesDemo.m)
illustrates the detected distance extrema and radial sign changes.

`coa.shooting.discretizeReference` samples a corrected CR3BP halo using the
ephemeris frame rate. `coa.shooting.continueHomotopy` checks that reference and
continues its shooting variables from epsilon = 0 to epsilon = 1 using
pseudo-arclength. Adaptive control starts at 0.02, bounds ordinary steps to
`[1e-5, 0.2]`, and halves rejected attempts. Pass
`'continuation', struct('step_control', 'fixed')` to retain fixed-step behavior:
a failed correction stops rather than reducing the step. Always inspect
`result.converged` and `result.reason` before using the returned patches.
`result.path`, `result.log`, and `result.options` retain the accepted points,
attempts, and settings. The returned `patches.kepler_times` remain reference
metadata, not recomputed Kepler times for the continued trajectory. Set the
`progress_fn` field of the `continuation` struct to a function handle to receive
each attempt's status; the circular demo prints these updates to the console.
Accepted events also carry the corrected `unknowns`. A `progress_fn` field in
the `segment` struct is called after each segment propagation with its
`start_time` and `duration`. `'fixed_epoch_index', j` holds patch `j`'s epoch
(`j >= 2`) at its reference value through continuation by adding one constraint
and multiplier (`eq:hh-epoch-anchor`). The log records bordered corrections,
total iterations including landing, step factors, ratios, tangent angles,
diagnostics and residual evaluations per attempt (excluding the initial
evaluation).

The perigee-only experiment is run from the module root:

```matlab
run(fullfile('experiments', 'ephemeris_halo', 'ephemerisHaloHomotopy.m'))
```

It fixes the first retained patch at lunar perigee, retains two revolutions with
one padded revolution on each side, and writes a report, figures, MAT data and
console log under `runs/ephemeris_halo/`. It requires local DE440 files and can
take substantial time; segment and attempt progress is printed. The coarse
`1e-7` solver-unit validation threshold checks independent continuity and frame
agreement, not ballistic stability. The eight-epoch sweep and granule-edge check
are deferred to later steps.

`ephemerisHaloLongBaseline.m` retains eight revolutions with two padding
revolutions on each side, and saves a reference frame plus an image and patch
data for each accepted attempt in `continuation-frames/` (rejected attempts are
only logged). Its 1e-3 weighted cost is a reported shape benchmark, not a
validation gate. Both experiments build the CR3BP reference by stacking the
corrected periodic halo one revolution at a time, scaling velocity by the local
Kepler rate, and check one-revolution closure instead of accumulating drift over
the full arc. Their per-patch position defects compare both states at the
propagated segment end epoch; the solver-unit state infinity norm remains the
continuity gate. The saved eight-revolution endpoint is in
[`data/ephemeris_halo/`](../../data/ephemeris_halo/README.md).

The circular synthetic-fixture demo runs from the module root:

```matlab
addpath(fullfile('experiments', 'ephemeris_halo'))
result = circularContinuationDemo();
comparison = pseudoArclengthDemo();
```

The demo requires the local `external/ephem_integrator` submodule and
`tests/support` fixture; it does not load or validate a DE440 continuation. It
uses a fixed step of 0.2 and `1e-10` segment tolerances for the fixture, and
independently propagates the endpoint arcs with `1e-12` tolerances. The separate
scalar fold demo compares fixed and adaptive steps, retries, and measured
residual evaluations; it does not propagate an ephemeris. The equations are in
[`ephemeris_halo_homotopy.tex`](../derivations/ephemeris_halo_homotopy.tex), and
[`ephemeris_halo_homotopy.md`](ephemeris_halo_homotopy.md) maps each label to
its code and tests.

## Tether and simulation

`coa.tether.radialTarget` and `coa.tether.correction` provide the radial
prescription and two-endpoint tether correction. The latter accepts a free-body
acceleration callback and can return fixed-time Jacobians.
`coa.tether.threeBodyRhs` provides the corresponding state-only three-body RHS
in the supplied time units, with body 3 free.
`coa.orbit.ephemerisPulsatingAcceleration` returns the `emframe` ephemeris
acceleration for the same pulsating state; it additionally requires
`external/ephem_integrator/toolbox/` on the MATLAB path.
`coa.orbit.pulsatingCr3bp` is the filter's free-body model: the CR3BP posed in
Kepler-scaled time, rewritten exactly for this state.

The `coa.sim` functions initialize and propagate ephemeris truth in pulsating
coordinates with the spring-damper tether. It uses fixed-scaled solver time,
preserves the physical reference length and rate, and performs forward/backward
rendezvous at the scenario's absolute times. The filter demo uses this path. Do
not pass pulsating states directly to fixed-scale measurement models. After
configuring DE440 ([ephemeris_setup.md](ephemeris_setup.md)), a standalone truth
run is:

```matlab
addpath('toolbox', fullfile('external', 'ephem_integrator', 'toolbox'))
config = coa.sim.ScenarioConfig();   % or ScenarioConfig('duration_s', 7200, ...)
ephemeris = coa.sim.loadEphemeris( ...
    config, fullfile('experiments', 'tether_filter', 'ephemeris-truth-config.json'));
initial = coa.sim.makeInitialEstimate(config, ephemeris);
scenario = coa.sim.propagateScenario(initial, config, ephemeris);
```

`coa.sim.ScenarioConfig` holds the validated scenario, tether, and filter
settings with their units and defaults (see `help coa.sim.ScenarioConfig`). The
nondimensional duration, the measurement times, the spring-damper parameters,
and the process noise are derived from the other settings unless set explicitly.
The loaded DE440 dynamics are not part of the configuration: pass
`loadEphemeris` output as the `ephemeris` argument.
`coa.sim.makeInitialEstimate` also returns a pulsating covariance and sampling
factor; `coa.sim.runFilter` and `coa.sim.runMonteCarlo` run the EKF against the
scenario, and `coa.sim.reportingStates` maps pulsating states to fixed-scale
rotating coordinates for plots. `coa.sim.quasiHaloReference` evaluates the saved
DE440 quasi-halo (`data/ephemeris_halo/`) at scenario times. The public API is
these functions plus `ScenarioConfig`, `loadEphemeris`, `prepareEphemeris`,
`propagateScenario` and `perturbInitialState`; the helpers they use live in
`coa.sim.internal` and may change without notice. The default process noise
(`ScenarioConfig.process_noise`) uses effective white-noise PSDs calibrated
against the default four-hour DE440 mismatch with a 55-minute averaging
interval, including common-mode tether acceleration. These PSDs approximate
uncertainty, not the plotted bias or correlation; they require reassessment for
a different scenario. The complete derivation and units are in
[`pulsating_filter.tex`](../derivations/pulsating_filter.tex);
[`pulsating_filter_math.md`](pulsating_filter_math.md) maps its equations to the
code. `coa.meas.pulsatingMeasurementModels` evaluates the existing sensors
through the fixed-time state map and transforms their Jacobians.

## Tether initial state

`coa.tether.initialState(com_state, length_nd, mass_2_fraction, ... spin_rate_nd, length_dot, direction)`
constructs the rotating-frame state `[p1; p2; v1; v2]` from a center-of-mass
state. The direction is a unit vector from the center of mass toward body 1 and
is used without normalization. The spin is inertial about +z; the nondimensional
frame rotates about +z at rate 1. See the function help for the input
conventions.

`coa.tether.frame(relative_position, relative_velocity)` constructs a
right-handed tether-aligned orientation using relative vectors in the same
coordinate frame. Its rows are the frame axes; it does not transform velocities
or covariances or add rotating-frame transport terms.

## Measurement models

The `coa.meas` package models measurements for the 18-element Cartesian state
`[r1; r2; r3; v1; v2; v3]`, in the same frame and nondimensional units used by
the dynamics. `coa.meas.models(state, sensors)` returns the predicted
measurements of the named sensor groups (default: all); optional second and
third outputs are the state Jacobian and measurement-noise covariance,
respectively. The Jacobian is evaluated only when requested. Noise covariances
are needed and validated only when the third output is requested.

`sensors` is a string array of names from `coa.meas.sensorNames()`, for example
`["dsn_range", "crosslink_range"]`:

| Sensor                 | Measurement rows                                |
| ---------------------- | ----------------------------------------------- |
| `ground_angles`        | Ground angles for bodies 1-3 (6)                |
| `onboard_angles`       | Relative camera and star-tracker angles (4)     |
| `camera_angular_size`  | Tether angular size (1)                         |
| `dsn_range`            | DSN ranges for bodies 1-3 (3)                   |
| `dsn_range_rate`       | DSN range rates for bodies 1-3 (3)              |
| `crosslink_range`      | Crosslink ranges, `r2-r3` then `r2-r1` (2)      |
| `crosslink_range_rate` | Crosslink range rates, `r2-r3` then `r2-r1` (2) |
| `gnss_position`        | Lunar PN&T/GNSS position for bodies 1-3 (9)     |

Selected groups are always stacked in the table's order, whatever the order of
`sensors`; rows within each group follow the order above and the corresponding
function documentation. An empty `sensors` (`strings(1, 0)`) returns no
measurement rows, and an unknown name is an error. The third output is block
diagonal across selected rows/groups; covariance fields are required only for
selected groups and must be finite, real, symmetric, positive definite matrices
of the documented size.

`[groups, angle_rows] = coa.meas.groups(sensors)` returns the selected sensor
names, display labels, and stacked row indices, plus the angular rows to wrap
during an EKF update. It uses the same group order as `coa.meas.models`.

`coa.meas.covariances(length_scale, speed_scale)` supplies nominal
measurement-noise covariances using characteristic scales in km and km/s. Both
scales must be finite and positive. These covariances describe sample noise, not
sensor bias or drift. The sensor table in `docs/derivations/ekf_equations.tex`
lists every implemented sensor by group name, with these nominal noise values.

## Filter update

`coa.filter.ekfUpdate(prior_state, prior_covariance, observation, measurement_model, angle_rows, max_iterations)`
applies a Joseph-form EKF measurement update to a prior estimate. The optional
`max_iterations` (default 1) relinearizes the model about the latest iterate for
an iterated EKF, with early exit on a small Mahalanobis step. It is
deterministic and takes an *observation*, not truth, so the same function serves
simulated and real data; simulated observations (and their random numbers) are
generated by the caller. `measurement_model` is a handle returning `[h, H, R]`
for a state, for example `@(x) coa.meas.models(x, sensors, covs)`. `angle_rows`
lists the angular measurement rows to wrap to `[-pi, pi)`.

Besides the posterior state and covariance, an `info` struct returns the
innovation, innovation covariance, gain, and post-fit residual and its
covariance. See `help coa.filter.ekfUpdate` for the full contract, and
`docs/derivations/ekf_health_diagnostics.tex` for the mathematical background.

`coa.filter.computeNees(errors, covariances, blocks)` computes normalized
estimation error squared for each trial, update, and caller-defined state block.
Errors have shape `[run, update, state]`; covariances have shape
`[state, state, update, run]` and use each trial's own covariance. Each block is
a struct with a `rows` vector of state indices. Selected covariance blocks must
be nonsingular.

`coa.filter.meanChiSquareBounds(run_count, dof, confidence)` returns two-sided
acceptance bounds for the mean of independent chi-square statistics, such as
ANEES. Degrees of freedom may be supplied as a scalar or matrix.

## Kalman-Bucy filter (continuous measurements)

`coa.filter.kalmanBucyFilter(times, initial_state, initial_covariance, record, dynamics, measurement_model, switch_rate, ...)`
runs the extended Kalman-Bucy filter for a continuous measurement
`dz = h(x) dt + dv` whose noise is given by its power spectral density `R`
(measurement units squared times time; a sensor sampled every `dt` with variance
`R_k` corresponds to `R = R_k * dt`, eq:kb-noise-density). It integrates the
robust (pathwise) form of Clark (1978), eq:kb-robust in
`docs/derivations/ekf_equations.tex`, which removes the white-noise term so
MATLAB's ODE solvers apply. `H` and `R` must be constant.

- `dynamics(t, x)` returns `[f, F, W]`: drift, Jacobian and process-noise
  density `W = G Q G'`. `measurement_model(x)` returns `[h, H, R]`.
- `record(t)` returns `[z~, c]`: the integrated measurement minus the integral
  of a reference prediction `c(t)` (for example `H x_ref(t)` along the filter
  model's prediction), and `c(t)` itself. The offset keeps `K z~` small.
- The run has a transient phase, until `lambda_max(H P H' R^-1)` falls to
  `switch_rate`, then a steady phase. Each phase has a form (`transient_form`,
  default `"information"`; `steady_form`, default `"covariance"`) and a solver
  (`transient_solver` and `steady_solver`, both default `ode45`). The defaults
  are the cheapest accurate pairing in the demo's comparison
  (`docs/notes/kalman_bucy_comparison/`); do not pair `"hamiltonian"` with an
  implicit solver in the transient (eq:kb-gain-pulse). The forms are
  `"covariance"` (eq:kb-robust), `"information"` (eq:kb-information-robust),
  `"square_root"` (eq:kb-sqrt) and `"hamiltonian"` (eq:kb-hamiltonian).
- `breakpoints` lists times where the record's derivative jumps (the sample
  times of a linearly interpolated record); both phases restart there, and the
  Hamiltonian form renormalizes. `abs_tol_scale` scales the default AbsTol, for
  RelTol sweeps.

`coa.filter.kalmanBucyRate` (eq:riccati), `coa.filter.kalmanBucyRobust`,
`coa.filter.kalmanBucyInformation`, `coa.filter.kalmanBucySquareRoot` and
`coa.filter.kalmanBucyHamiltonian` are the right-hand sides it integrates. Two
fixed-step alternatives take the same inputs plus a step:
`coa.filter.kalmanBucySplitStep` (Strang splitting with an exact measurement
step, eq:kb-split) and `coa.filter.kalmanBucyEulerMaruyama`
(eq:kb-euler-maruyama, explicit; unstable for a large prior).
`coa.filter.processNoise` also returns a factor `G` with `W = G G'`, for
simulating process noise.

`experiments/kalman_bucy/kalmanBucyDemo.m` runs it on the tethered three-body
system in the classical CR3BP with continuous position measurements of all three
bodies, compares every integration method on a transient arc and a steady arc
(`kalmanBucySupport.compareMethods`), and checks consistency by Monte Carlo.
Settings are in `kalmanBucySupport.demoOptions`; output (figures, `report.md`,
`results.mat`) goes to `runs/kalmanBucyDemo/<timestamp>/`.
`experiments/kalman_bucy/kalmanBucyGpsCases.m` re-runs the single realization
and the Monte Carlo with anisotropic position-fix noise for an Earth-Moon L1
user (`kalmanBucySupport.gpsCases`: GPS only, and GPS plus lunar PNT under one
clock, each at the best and worst end of its range), every case on the same
truths and noise draws; output in `runs/kalmanBucyGpsCases/<timestamp>/`.

Run `experiments/tether_filter/tetherFilterDemo.m` in MATLAB for an example that
propagates the tethered three-body estimate and covariance for four hours,
applying six noisy measurement updates, with the last update 30 minutes before
the end. The iterated EKF uses Joseph-form covariance updates and all eight
implemented measurement groups. The script holds the high-level workflow. The
scenario, filter, Monte Carlo, coordinate, and ephemeris functions are in
`coa.sim`; the configuration, analysis, and plotting helpers are in
`experiments/tether_filter/+tetherFilterDemoSupport`.

The demo displays the truth trajectories of the three bodies, alongside the
payload-to-catch range and inbound speed. The prediction history creates one
figure per body, with absolute componentwise position and velocity errors and
shaded regions below the positive 3-sigma bounds on logarithmic y-axes. Exact
zero values cannot appear on a logarithmic axis. The range plot marks
measurement times, the RMSE plot uses logarithmic y-axes, and relative-state
corner plots show velocity uncertainty in m/s.

The scenario is the default `coa.sim.ScenarioConfig`. Monte Carlo, analysis, and
plot settings are in
`experiments/tether_filter/+tetherFilterDemoSupport/demoOptions.m`. Each plot is
controlled by `options.plot_modes` (`prediction_history`, `trajectory`, `anees`,
`rmse`, `innovations`, `residuals`, `corner`, `relative_corner`). Set a plot to
`"off"` to skip it (including its data preparation), `"save"` to export it to
`options.plot_output_folder` as `options.plot_file_format` at
`options.plot_resolution` dpi and close it, or `"show"` to display it. For batch
or parallel runs, set every mode to `"off"` or `"save"`.

## Run the filter demo

After configuring DE440 ([ephemeris_setup.md](ephemeris_setup.md)), run from the
repository root:

```powershell
matlab -batch "run(fullfile('experiments', 'tether_filter', 'tetherFilterDemo.m'))"
```

For a standalone comparison of free-body ephemeris and CR3BP accelerations along
the same ephemeris truth trajectory, run
`experiments/tether_filter/tetherAccelerationComparison.m`. It propagates the
demo's pulsating truth and maps it to fixed-scale rotating coordinates before
comparing. The truth propagation retains tether coupling, but the comparison
excludes tether forces. It uses the shared scenario configuration and DE440
setup, without running the filter or Monte Carlo trials. CR3BP is evaluated
using the DE440 Earth--Moon mass ratio, instantaneous Earth--Moon separation,
and Kepler rate `sqrt((GM_Earth + GM_Moon) / separation^3)`. The inverse
transformation includes separation and Kepler-rate derivatives. Differences are
rotating-coordinate accelerations, including frame-motion terms, rather than
gravity alone. This comparison does not change the filter's CR3BP model.
