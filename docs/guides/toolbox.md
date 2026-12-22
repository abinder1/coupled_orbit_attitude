# Toolbox guide

How to use the `coa` packages and run the tether filter demo. Run the snippets
from the repository root. `help <function>` gives each function's full contract.

## Pulsating-frame utilities

The rotating-to-pulsating and pulsating-to-rotating state and acceleration maps,
and the Earth-Moon separation, are in `emframe.orbit` (`rotatingToPulsating`,
`pulsatingToRotating`, `*Acceleration`, `earthMoonSeparation`).
`coa.frame.pulsatingFrameScales` adds the Kepler rate, which scales the filter's
gravity and is the halo continuation's clock;
`coa.frame.scales(time, parameters)` evaluates it at a solver time, with the
mass ratio `mu` and the frame's angular velocity and acceleration; and
`coa.frame.pulsatingThreeBodyJacobian` maps the 18-element pulsating state. The
pulsating state is `[rho; v]`, where `v = d(rho)/dt` in the integrator's time
unit (`d(rho)/d(tau)` in solver units), the same convention as
`emframe.dynamics.pulsatingRotating`. The rotating velocity and acceleration are
coordinate derivatives. Frame quantities must use consistent physical or
fixed-scaled length and time units.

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
a failed correction stops rather than reducing the step. A trial point that
cannot be propagated (a segment duration that is not positive, an epoch outside
the prepared ephemeris, a trajectory into a singularity) counts as a rejected
attempt; any other error stops the run. `landing_tolerance` in the same struct
tightens only the last correction, at epsilon = 1. Always inspect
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
agreement, not ballistic stability. The granule-edge check is deferred; the
eight-revolution baseline below replaces the planned eight-epoch sweep.

`ephemerisHaloLongBaseline.m` retains eight revolutions with two padding
revolutions on each side, and saves a reference frame plus an image and patch
data for each accepted attempt in `continuation-frames/` (rejected attempts are
only logged). Its 1e-3 weighted cost is a reported shape benchmark, not a
validation gate, and so is its frame check: the halo's unstable multiplier is
about 267 per revolution, so over eight revolutions round-off grows past any
useful threshold. The two-revolution run gates on both. Both experiments build
the CR3BP reference by stacking the corrected periodic halo one revolution at a
time, scaling velocity by the local Kepler rate, and check one-revolution
closure instead of accumulating drift over the full arc. Their per-patch
position defects compare both states at the propagated segment end epoch; the
solver-unit state infinity norm remains the continuity gate. The saved
eight-revolution endpoint is in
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

Three more demos check single pieces. `haloCorrectionDemo()` corrects the
configured halo seed at the JPL and the DE440 Earth-Moon mass ratios and plots
both; it needs no ephemeris files. `homotopySegmentDemo(config_path)` propagates
a DE440 segment at epsilon = 0, 0.5 and 1 and checks its partials against
central differences. `referenceContinuityDemo(config_path)` discretizes one
corrected revolution with DE440 frame scales, checks a Jacobian-vector product
of the continuity constraints against finite differences and corrects a
perturbed reference. The two DE440 demos need the local files of
[ephemeris_setup.md](ephemeris_setup.md); `config_path` is optional and defaults
to the tether filter's DE440 config.

## Tether and simulation

`coa.tether.radialTarget` and `coa.tether.pulsatingTetherAccel` provide the
radial prescription and two-endpoint tether correction. The latter accepts a
free-body acceleration callback and can return fixed-time Jacobians.
`coa.tether.threeBodyRhs` provides the corresponding state-only three-body RHS
in the supplied time units, with body 3 free.
`coa.orbit.ephemerisPulsatingAcceleration` returns the `emframe` ephemeris
acceleration for the same pulsating state; it additionally requires
`external/ephem_integrator/toolbox/` on the MATLAB path.
`coa.orbit.pulsatingEarthMoon(state, frame)` is the filter's free-body model:
the Earth's and Moon's point-mass gravity, exact for the changing separation and
the turning, tilting axes in `coa.frame.scales` output.
`coa.orbit.pulsatingCr3bp` is the CR3BP posed in Kepler-scaled time, the start
of the halo continuation; where the separation changes, it makes a spinning
tether speed up or slow down (`eq:pf-cr3bp-model-error`).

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
parameters = coa.sim.loadEphemeris(config, coa.sim.ephemerisConfigPath());
initial = coa.sim.makeInitialEstimate(config, parameters);
scenario = coa.sim.propagateScenario(initial, config, parameters);
```

`coa.sim.ScenarioConfig` holds the validated scenario, tether, and filter
settings with their units and defaults (see `help coa.sim.ScenarioConfig`). It
rejects a `tether_direction` that is not a unit vector; measurement times
outside the scenario are an error when set or, past its end, when first read.
The nondimensional duration, the measurement times, the spring-damper
parameters, and the process noise are derived from the other settings unless set
explicitly. The loaded DE440 dynamics are not part of the configuration: pass
`loadEphemeris` output as the `parameters` argument.
`coa.sim.makeInitialEstimate` also returns a pulsating covariance and sampling
factor; `coa.sim.runFilter` and `coa.sim.runMonteCarlo` run the EKF against the
scenario, and `coa.sim.reportingStates` maps pulsating states to fixed-scale
rotating coordinates for plots. `runFilter`, `runMonteCarlo` and
`coa.sim.perturbInitialState` take a `RandStream` as their first input and draw
all their noise from it, never from the global stream.
`coa.sim.quasiHaloReference` evaluates the saved DE440 quasi-halo
(`data/ephemeris_halo/`) at scenario times. `coa.sim.parkedPayloadState` is the
initial state for tether-only runs, with the payload parked on the catch
mechanism. The public API is these functions plus `ScenarioConfig`,
`loadEphemeris`, `prepareEphemeris`, `propagateScenario` and
`perturbInitialState`; the helpers they use live in `coa.sim.internal`
(subpackages `truth`, `estimate`, `initial` and `report`) and may change without
notice. The default process noise (`ScenarioConfig.process_noise`) uses
effective white-noise PSDs calibrated against the four-hour DE440 mismatch of
the filter's Earth-Moon model with a 55-minute averaging interval, including
common-mode tether acceleration. One set, the largest over five start times
across half a lunar month, serves every start; the two tether channels, whose
mismatch is nearly zero, hold a floor instead.
`experiments/tether_filter/tetherNoiseCalibration.m` repeats the calibration and
prints it beside the stored values. These PSDs approximate uncertainty, not the
plotted bias or correlation; they require reassessment for a different scenario.
The complete derivation and units are in
[`pulsating_filter.tex`](../derivations/pulsating_filter.tex);
[`pulsating_filter_math.md`](pulsating_filter_math.md) maps its equations to the
code. `coa.meas.pulsatingModels` evaluates the existing sensors through the
fixed-time state map and transforms their Jacobians.

## Tether initial state

`coa.tether.initialState(com_state, eta, tether)` constructs the rotating-frame
state `[p1; p2; v1; v2]` from a center-of-mass state and a struct `tether` with
the nondimensional fields `length`, `length_rate`, `spin_rate` and `direction`.
The direction is a unit vector from the center of mass toward body 1; any other
length is an error. The spin is inertial about +z; the nondimensional frame
rotates about +z at rate 1. See the function help for the input conventions.

`coa.tether.alignedAxes(relative_position, relative_velocity)` constructs a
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

`coa.filter.ekfUpdate(prior_state, prior_covariance, observation, measurement_model, "angle_rows", angle_rows, "max_iterations", max_iterations)`
applies a Joseph-form EKF measurement update to a prior estimate. The name-value
option `max_iterations` (default 1) relinearizes the model about the latest
iterate for an iterated EKF, with early exit on a small Mahalanobis step. It is
deterministic and takes an *observation*, not truth, so the same function serves
simulated and real data; simulated observations (and their random numbers) are
generated by the caller. `measurement_model` is a handle returning `[h, H, R]`
for a state, for example `@(x) coa.meas.models(x, sensors, covs)`. The
name-value option `angle_rows` lists the angular measurement rows to wrap to
`[-pi, pi)`.

Besides the posterior state and covariance, an `info` struct returns the
innovation, innovation covariance, gain, post-fit residual and its covariance,
the number of iterations, and `converged`, false when an iterated update used
all its iterations without settling (at most `config.ekf_iterations`, 20 by
default, in the `coa.sim` runs), and for the ordinary one-pass EKF, which does
not test it. `runMonteCarlo` keeps that flag for every run and update, and the
demo prints how many iterated updates did not converge. See
`help coa.filter.ekfUpdate` for the full contract, and
`docs/derivations/ekf_health_diagnostics.tex` for the mathematical background.

Before each update the filter widens its covariance for the tether's curvature
(`coa.filter.tetherCurvatureCovariance(state, covariance, eta)`). Without
measurements the filter keeps knowing the tether's length (to 1.7 m) but slowly
loses its direction, so the far end could be anywhere on an arc. A covariance
can only describe a flat, thin ellipsoid along that arc, and the truth ends up
outside it. The widening depends on how long the filter coasts: it adds 0.2 m
along the tether after 35 minutes, the default time between updates, where its
effect is negligible, 1.8 m after 105 minutes and 7.1 m after 210 minutes, where
leaving it out makes the filter overconfident. It acts at the updates and on the
covariance at the end of the scenario. The sigma bands between updates in the
prediction-history plots leave it out, so after a long coast they are too narrow
along the tether. The derivation is in `pulsating_filter.tex`
(`sec:pf-tether-curvature`).

`coa.filter.computeNees(errors, covariances, blocks)` computes normalized
estimation error squared for each trial, update, and caller-defined state block.
Errors have shape `[run, update, state]`; covariances have shape
`[state, state, update, run]` and use each trial's own covariance. Each block is
a struct with a `rows` vector of state indices. Selected covariance blocks must
be positive definite; one that is not, as when a filter runs without process
noise, is an error.

`coa.filter.meanChiSquareBounds(run_count, dof, confidence)` returns two-sided
acceptance bounds for the mean of independent chi-square statistics, such as
ANEES. Degrees of freedom may be supplied as a scalar or matrix.

## Kalman-Bucy filter (continuous measurements)

`coa.filter.kalmanBucy.runFilter(times, initial_state, initial_covariance, record, dynamics, measurement_model, switch_rate, ...)`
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
  (`docs/notes/kalman_bucy_comparison/`). `"hamiltonian"` with an implicit
  solver in the transient is an error, because the estimate comes out wrong
  (eq:kb-gain-pulse). The forms are `"covariance"` (eq:kb-robust),
  `"information"` (eq:kb-information-robust), `"square_root"` (eq:kb-sqrt) and
  `"hamiltonian"` (eq:kb-hamiltonian).
- `breakpoints` lists times where the record's derivative jumps (the sample
  times of a linearly interpolated record); both phases restart there, and the
  Hamiltonian form renormalizes. `abs_tol_scale` scales the default AbsTol, for
  RelTol sweeps.

`coa.filter.kalmanBucy.rate` (eq:riccati), `coa.filter.kalmanBucy.robustRhs`,
`coa.filter.kalmanBucy.informationRhs`, `coa.filter.kalmanBucy.squareRootRhs`
and `coa.filter.kalmanBucy.hamiltonianRhs` are the right-hand sides it
integrates. Two fixed-step alternatives take the same inputs plus a step:
`coa.filter.kalmanBucy.splitStep` (Strang splitting with an exact measurement
step, eq:kb-split) and `coa.filter.kalmanBucy.eulerMaruyama`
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
truths and noise draws; output in `runs/kalmanBucyGpsCases/<timestamp>/`, where
`metrics.txt` lists final sigmas and errors and the times to reach given sigmas.
Its Monte Carlo is saved after every run: after a crash, run the script again
and it continues after the last finished run.

Run `experiments/tether_filter/tetherFilterDemo.m` in MATLAB for an example that
propagates the tethered three-body estimate and covariance over the scenario
`coa.sim.ScenarioConfig` sets by default (its duration, measurement count and
final-measurement margin), applying a noisy measurement update at each
measurement time. The iterated EKF uses Joseph-form covariance updates and the
measurement groups `config.measurement_sensors` names (all of them by default).
The script holds the high-level workflow. The scenario, filter, Monte Carlo,
coordinate, and ephemeris functions are in `coa.sim`; the configuration and
analysis helpers are in `experiments/tether_filter/+tetherFilterSupport`, with
the plots in its `+plots` and the printed reports in its `+reports` subpackage.

The demo displays the truth trajectories of the three bodies, alongside the
payload-to-catch range and inbound speed. The prediction history creates one
figure per body, with absolute componentwise position and velocity errors and
shaded regions below the positive 3-sigma bounds on logarithmic y-axes. Exact
zero values cannot appear on a logarithmic axis. The range plot marks
measurement times, the RMSE plot uses logarithmic y-axes, and relative-state
corner plots show velocity uncertainty in m/s. Above its diagonal a corner plot
prints each correlation of the runs and, in parentheses, that minus the
predicted one, which sets the color. The
[corner-plot note](../notes/corner_plot_correlations.md) explains the
correlations the corner plots show and why the runs disagree with some of them.

The scenario is the default `coa.sim.ScenarioConfig`. Monte Carlo, analysis, and
plot settings are in
`experiments/tether_filter/+tetherFilterSupport/demoOptions.m`. Each plot is
controlled by `options.plot_modes`, whose keys `demoOptions` names;
`coa.figures.checkModes` stops the run before it starts on a key `demoOptions`
does not name, a missing one, or a mistyped mode. Set a plot to `"off"` to skip
it (including its data preparation), `"save"` to export it to
`options.output_folder` (a new `runs/tether_filter/<timestamp>` folder for each
run) and close it, `"show"` to display it, or `"both"` to display and export it.
For batch or parallel runs, set every mode to `"off"` or `"save"`.

The experiments share one figure contract, in `coa.figures`: their options carry
`plot_modes` (one of the four modes per plot, checked by
`coa.figures.checkModes` before the run) and `output_folder` (from
`coa.figures.outputFolder`, `runs/<experiment>/<timestamp>`).
`coa.figures.finish` gives every figure the same style (`coa.figures.style`:
9-point Arial, thin gray axes, a faint grid) and writes the saved ones as png at
150 dpi unless the experiment's options set `plot_formats` or `plot_resolution`;
`coa.figures.palette` holds the shared colorblind-safe colors.

## Run the filter demo

After configuring DE440 ([ephemeris_setup.md](ephemeris_setup.md)), run from the
repository root:

```powershell
matlab -batch "run(fullfile('experiments', 'tether_filter', 'tetherFilterDemo.m'))"
```

For a standalone comparison of the ephemeris and the filter model's free-body
accelerations along the same ephemeris truth trajectory, run
`experiments/tether_filter/tetherAccelerationComparison.m`. It propagates the
demo's pulsating truth and maps it to fixed-scale rotating coordinates before
comparing. The truth propagation retains tether coupling, but the comparison
excludes tether forces. It uses the shared scenario configuration and DE440
setup, without running the filter or Monte Carlo trials. The filter's model is
`coa.orbit.pulsatingEarthMoon`, so the difference is what the filter leaves out,
chiefly the Sun's tide. Differences are rotating-coordinate accelerations,
including frame-motion terms, rather than gravity alone.
