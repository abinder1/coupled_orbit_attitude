# Changelog

## [Unreleased]

- The GNSS supplement walks through one day of visibility (1 January 2027)
  before the covariances: Earth blocking, C/N0 against off-boresight angle and
  trackable satellites, from `checkVisibilityDay`, whose three figures now
  follow the AIAA rules and which also prints the sample, satellite and
  per-constellation blocked counts, the signals past the body cut and the mean
  range of the unblocked signals.
- The GNSS supplement after a cold review: Table 3 stays in its section, the
  uncovered-fix tail is 1% of all fixes, R90's standard deviations no longer
  reuse sigma, the abstract calls R90 the smallest covariance found, internal
  code and folder names are gone, acronyms are defined at first use, and the
  one-day sections no longer repeat each other; the L1 distance reads 326,000 km
  on average, and the nomenclature gains EIRP(theta).
- The GNSS supplement drops its one-month section: Table 2 already gives every
  month's fix share.
- Every GNSS figure is also saved as a `.fig` beside its `.png` and `.pdf`
  (`gnssL1Support.figures.write`), saved visible so it opens on a double click:
  a figure is tuned by hand in the `.fig` while drafted, and the script is
  changed to match once it is final.
- The GNSS figures follow the AIAA figure rules: 12 pt Times New Roman at print
  size (16.5 cm text width), axis labels as "Name, unit", no titles in the
  image, capitalized names, and legends inside the axes on a plain patch. Each
  part of a multi-part figure is its own file
  (`gnssL1Support.figures.createPanel` and `writePanels`, replacing
  `labelPanels`), so the supplement labels it a), b), ... with a short
  description below it, as JGCD papers do. Median lines of `drawBand` stay above
  every band.
- New supplement `docs/notes/gnss_l1_noise/` (LaTeX, 25 pages, laid out with the
  AIAA journal template `new-aiaa.cls`, which needs the newtx fonts): every
  choice, assumption and source behind the GNSS measurement covariance R = (70
  km, 800 m, 800 m)^2 at L1 and its noise density R dt with dt = 10 s, with the
  numbers `checkCovarianceYear` and `checkCovarianceDay` print. Build it with
  `latexmk -pdf` in that folder.
- One constant R for the 2027 GNSS fixes at L1: `checkCovarianceYear` reads the
  year run (`gnssL1Support.loadYear`), prints every year number and fits the
  smallest diagonal R in rotating axes that covers 90% of the fixes
  (`gnssL1Support.covariance.smallestDiagonal`): sigma 65,651 m along the Earth
  line and 702 m and 754 m across it. The rounded R = (70 km, 800 m, 800 m)^2
  covers 91.11% of the fixes. It draws four figures (`year_history`,
  `year_entries`, `coverage`, `containment`) through the new
  `gnssL1Support.figures.year` package.
- `checkCovarianceYear` also prints the days when under 80% of samples have a
  fix and the strongest periods of the daily x-z correlation: both repeat about
  every 27 days.
- GNSS position covariance at L1: `gnssL1Support.link.positionCovariance` gives
  the 3x3 fix covariance P = k sigma^2 (H'H)^-1 in the rotating axes (sigma 10
  m, one clock term, k = 1.0036 for a 2.0 ns time offset between
  constellations), from the receiver and axes of the new
  `gnssL1Support.l1Receiver`. `checkCovarianceDay` draws one day of semi-axes
  and ellipses: over 2027-01-01 the median 1-sigma semi-axes are 21 km along the
  Earth line and 204 m and 131 m across it.
- New `experiments/gnss_l1/`, the start of the GNSS noise study at Earth-Moon
  L1: `fetchGnssElements` saves CelesTrak's GPS, GLONASS, Galileo and BeiDou
  element sets to `data/gnss_l1/celestrak_<YYYYMMDD>/`, and
  `gnssL1Support.elements.propagate` propagates them with Mice's SGP4 and
  rotates TEME to J2000 through the new `data/gnss_l1/teme.tf` frame kernel. The
  local config gains `EMFRAME_MICE_ROOT` and `EMFRAME_LSK` for it.
- GNSS visibility at L1: `gnssL1Support.link.signalGeometry` gives each signal's
  range, off-boresight angle and Earth blocking (1000 km ionosphere mask),
  `carrierToNoise` the LuGRE link budget with the 14 dBi antenna, and
  `trackable` the C/N0 and trackable mask against 23 dB-Hz.
- Published GNSS transmit patterns: `gnssL1Support.patterns.forTypes` gives the
  EIRP of each transmitter type, from the GPS III SVN79 L1 table (new
  `data/gnss_l1/gps_iii_svn79_l1_directivity.csv`, used for every type but
  Galileo) and the Galileo GRAP E1 sheet, read from the folder the new local
  config key `GNSS_PATTERNS_ROOT` names. `checkTransmitPatterns` and
  `checkVisibilityDay` draw the check figures. GLONASS gets the GPS III pattern
  widened by 2.5 deg (Peters et al. 2026, eq. 4), and every GPS block the GPS
  III power, 11.9 dBW. Over 2027-01-01 L1 tracks 5.54 satellites on average, 4
  or more in 88% of samples.
- The long experiments (filter demo, noise calibration, quasi-halo demo, halo
  homotopy) stop with `coa:compiled:requireCurrent:NotCurrent` when the compiled
  integrations are missing or out of date and MATLAB Coder is installed.
  `COA_ALLOW_UNCOMPILED=1` lets them run in MATLAB. A clone that was never
  compiled now warns once too.
- The halo code runs compiled: `coa.orbit.correctHalo`,
  `coa.shooting.propagateSegment` and `discretizeReference`,
  `coa.sim.quasiHaloReference`, `coa.frame.embInertialStates` and the homotopy
  run's reference and validation. The single-perigee run takes 1.3 s (was 15.5
  s), 1 s of it git and saving files. Results move by up to 4e-8, as far as the
  old code moves when its initial state changes in the last digit.
- `coa.shooting.propagateSegment` accepts only `RelTol` and `AbsTol` in its
  `ode` option, both scalar; any other field is now
  `coa:compiled:odeTolerances:UnsupportedOption`. An early stop in
  `discretizeReference` is `coa:util:integrateToEnd:IncompletePropagation`.
- The filter runs compiled, and Monte Carlo trials run on every core: a trial
  takes 0.0023 s (was 0.42 s). The default filter demo's computation, 100 trials
  included, takes 0.4 s (was 48 s), or 0.55 s the first time in a session.
  Results agree to round-off: NEES to 7e-7 of its largest value, as far as the
  old code moves when its initial state changes in the last digit.
- `filterRhs`, `measurementUpdate` and `reportingUpdate` are gone from the
  toolbox, which runs `filterRate`, `updateFromDraw` and `mapUpdate` instead.
- `coa.sim.internal.estimate.filterPass` returns `samples` of each segment
  instead of the solver's `segments`: 0.4 MB a pass (was 22 MB). Its noise is
  drawn before the pass, in the same order, so a seed gives the same draws.
- The maps to reporting coordinates are compiled too
  (`coa.compiled.kernel.reportingMaps`).
- **New:** `buildtool compile` compiles the integrations of
  `coa.compiled.kernel` with MATLAB Coder, if it is installed. They then run in
  place of their MATLAB source until a toolbox file changes. The truth takes
  0.03 s (was 1.1 s) and the initial estimate 0.03 s (was 1.2 s).
- `coa.sim.internal.truth.rendezvousState` takes the tether's settings and the
  prepared dynamics instead of two rate functions, and `propagateSingleBody` is
  gone.
- The filter's rate forms only the upper triangle of the covariance's rate
  (`coa.sim.internal.estimate.filterRate`) and skips the zero blocks of its
  Jacobian. Its settings are read and checked once (`filterModel`).
- `coa.frame.epochParameters` evaluates the ephemeris once for everything at one
  time. The truth's three bodies share it, so a truth rate call takes about half
  the time. `coa.sim.internal.truth.truthRhs` is replaced by `truthRate`, which
  takes the tether's settings (`tetherModel`) instead of the config.
- `coa.meas.plan` lists the selected measurements as plain numbers, and
  `coa.meas.evaluatePlan` evaluates them. `coa.meas.models` uses both; its
  results are unchanged.
- The `emframe` submodule moves to `ephem_integrator`
  `improve/2026-12-28-plain-series`: an ephemeris rate call costs 15 to 30%
  less, the DE440 files are read once and then kept (2.8 s, then 0.07 s), and
  reading them takes a small part of the memory. Results agree to round-off.
- The filter runs about twice as fast again: one pass of the default scenario,
  and so one Monte Carlo trial, takes 0.5 s (was 1.0 s). A call of its rate
  function takes 0.31 ms (was 0.70 ms). `coa.sim.internal.estimate.filterRhs`
  now takes `(config, parameters)`, reads and checks the settings once, and
  returns the function ode113 integrates. The math of the public `coa.orbit`,
  `coa.tether` and `coa.filter` functions it needs moved to unchecked functions
  in their `internal` packages, which the public functions call after checking
  their inputs. Results change by less than 1e-6 sigma. Two error identifiers
  change: a bad `accel_fn` output is now `MATLAB:freeAccelerations:...`, and a
  bad `frame.separation_accel` is `MATLAB:validators:...`.
- A state or covariance that turns NaN or Inf during a filter run stops it with
  `coa:sim:internal:filterRate:NonFinite` (was an input-check error of
  `coa.filter.stateCovarianceRhs`).
- The filter runs about twice as fast: one pass of the default scenario takes
  1.0 s (was 2.5 s). Each propagation segment now sets the covariance's `AbsTol`
  from the sigmas expected by its end
  (`coa.sim.internal.estimate.filterOdeOptions`), with the old fixed 1e-24 as
  the floor. That value alone was below round-off and forced needless steps.
  `RelTol` is 1e-10 (was 1e-9) and the state's `AbsTol` 1e-12 (was 1e-10), both
  the truth's. Over 12 scenarios, zero initial sigmas included, every segment
  ends within 1e-3 sigma in state and 1e-3 of the variance in the worst
  covariance direction. Filter results change slightly.
- `tetherFilterDemo`'s corner plots print the runs' correlation in each upper
  cell, with the mismatch (sample minus predicted) below it in parentheses. They
  printed only the mismatch. The color still shows the mismatch.
- The `emframe` submodule moves to `ephem_integrator` main at `a3e7ad0`, which
  renames `emframe.de440.load` to `emframe.de440.readConfigured`. The three
  callers here follow; results are unchanged.
- `coa.sim.ScenarioConfig`'s default `ekf_iterations` is 20 (was 5). After a
  coast of about three hours or more some updates needed more than 5 iterations.
  Updates still stop as soon as they converge.
- **Filter results change:** the predicted covariance is widened for the
  tether's curvature before every update and at the end of the scenario, by the
  new `coa.filter.tetherCurvatureCovariance` (`eq:pf-curvature-split`). After a
  long coast the tether's direction is known much worse than its length, so its
  error lies on an arc that a covariance misses, and the filter was
  overconfident at its next update. With one update after 210 minutes the ANEES
  falls from 23.9 to 17.9 (95% bounds 16.8 to 19.2), and with the default six
  updates the results stay the same. The term's RMS size grows with the square
  of the direction sigma: 0.2 m along the tether after a 35-minute coast, 7.1 m
  after 210 minutes. `coa.sim.runFilter`'s sigma bands between updates leave it
  out.
- **Breaking:** two `coa.tether` functions take named structs instead of long
  lists of scalars. Results are bit-identical.
  - `coa.tether.springDamperAccel(t, x1, x2, eta, initial_length, length_dot, stiffness, damping, accel_fn)`
    -> `coa.tether.springDamperAccel(t, x1, x2, eta, reference, accel_fn)`, with
    the struct `coa.tether.linearReference` returns at the same `t`. A nonzero
    `reference.acceleration` now counts. The struct fields must be doubles.
  - `coa.tether.initialState(com_state, length_nd, eta, spin_rate_nd, length_dot, direction)`
    -> `coa.tether.initialState(com_state, eta, tether)`, with fields `length`,
    `length_rate`, `spin_rate` and `direction`, all doubles. A `direction` that
    is not a 3x1 unit vector is now an error, as in `coa.sim.ScenarioConfig`.
- Labels that say what is shown: `reportFilterRun` prints the normalized
  innovation squared per measurement row instead of a norm over radians, ranges
  and range rates; the post-fit residual figure counts the points whose
  predicted sigma is raised to its floor (19 of 180 in the default run);
  `tetherQuasiHaloDemo`'s panel (c) is the integration error in the tether's
  length, not stretch; and `reportRelativeState` says its RMS includes the mean
  error.
- `ephemerisHaloLongBaseline` reports its frame check instead of gating on it
  (new `enforce_frame_check` option, true by default), and now passes
  validation. The halo's unstable multiplier is about 267 per revolution, so
  over eight revolutions round-off grows past any useful threshold.
  `ephemerisHaloHomotopy` still gates on it.
- `ephemerisHaloLongBaseline` corrects its epsilon-one point to 2e-8, with the
  new `landing_tolerance` option of `coa.shooting.pseudoArclength`. Its maximum
  segment defect falls from 2.46e-7 to 4.33e-8 and meets the 1e-7 gate, for 13
  more residual evaluations (42 instead of 29). The cause was the 3e-5 residual
  tolerance, not the integration tolerance. `ephemerisHaloHomotopy` is
  unchanged.
- `coa.shooting.pseudoArclength`:
  - it starts toward its target. A target below the starting epsilon used to
    walk away until the steps ran out; `'start_direction', 'increasing'` keeps
    the old direction, to reach a target behind a fold as `pseudoArclengthDemo`
    does.
  - a trial step that cannot be propagated is rejected and halved instead of
    losing every accepted point: a segment duration that is not positive (now
    `coa:shooting:propagateSegment:InvalidTimeSpan`), an epoch outside the
    prepared ephemeris, or a trajectory into a singularity. Any other error
    still stops the run.
  - `info.reason` no longer keeps an earlier rejection's reason after an
    accepted step.
- `coa.orbit.correctHalo` rejects a solution that is an equilibrium point or
  two, three or four revolutions of the orbit; it used to return them as
  converged.
- `coa.figures.finish` errors on an unknown plot mode, and on empty
  `plot_formats` in a mode that writes files; both used to write nothing.
- `coa.filter.computeNees` errors on a covariance block that is not positive
  definite. A filter without process noise could give values such as -219.
- **Breaking:** `coa.sim.ScenarioConfig` rejects a `tether_direction` that is
  not a unit vector (`[1; 1; 0]` started a 200 km tether at 283 km; error id
  `coa:validate:mustBeUnitVector:NotUnit`), measurement times at or before 0 or
  past the end of the scenario, and a `duration_s` no longer than the default
  schedule's final margin. A negative `spin_rate` gives positive damping.
  `coa.frame.embInertialStates` rejects a different number of times and states
  instead of returning zero columns.
- The residual and defect panels of `haloCorrectionDemo`,
  `referenceContinuityDemo` and the continuation frames have the logarithmic
  y-axes they were meant to have: `hold on` before `semilogy` kept them linear.
- `coa.filter.ekfUpdate`'s `info` has `converged`, false when an iterated update
  used all its iterations without settling. `coa.sim.runMonteCarlo` keeps it for
  every run and update, and `tetherFilterDemo` prints how many did not converge
  (0 of 600 in the default scenario).
- `coa.sim.runMonteCarlo` keeps `anees` as `[update, block]` with a single
  measurement update (it was `[block, 1]`, so `reportAnees` printed a wrong
  value and then failed), and `plotRmse` plots one point per tile there instead
  of 18.
- `tetherAccelerationComparison` compares the ephemeris with the filter's
  Earth-Moon model. In `tetherFilterSupport.compareAccelerations`' result,
  `cr3bp_free` is now `model_free` and `kepler_rate` is gone.
- New `tetherFilterSupport.calibrateProcessNoise` and the script
  `experiments/tether_filter/tetherNoiseCalibration.m`: the process-noise
  calibration, which existed only as four numbers. With the former model it
  reproduces the former PSDs.
- **Filter results change:** the filter's free-body model is now
  `coa.orbit.pulsatingEarthMoon` instead of `coa.orbit.pulsatingCr3bp`, which
  let a spinning tether's modeled spin follow the square root of the Earth-Moon
  distance (3.7 km of tether error after four hours without measurements, 6.9
  days after the default start). The new model keeps the inertial spin
  (`eq:pf-spin-conservation`). The process noise is recalibrated to match: one
  set of PSDs for every start time, with payload noise 4 times and common noise
  1.7 times lower than before, and the two tether channels at a floor of 1/100
  of their former values. The halo continuation still starts from
  `coa.orbit.pulsatingCr3bp`, and its results are unchanged.
- New `coa.orbit.pulsatingEarthMoon(state, frame)`: the exact Earth-Moon
  point-mass acceleration of a pulsating state and its partials, for any Moon
  motion (`eq:pf-earth-moon-acceleration`). It shares its gravity with
  `coa.orbit.cr3bp`, whose results are unchanged.
- `coa.frame.scales` also returns the Earth-Moon axes' `angular_velocity` and
  `angular_accel`, so the Moon query it reads must have all four columns (jerk
  included).
- `tetherAccelerationComparison` draws its figure again: its plotting local
  function could not see the script's import of `tetherFilterSupport.toMinutes`
  and now calls it by its full name. `TetherAccelerationComparisonTest` runs the
  whole script on a synthetic ephemeris.
- **Breaking:** names that say what each function returns (an ODE right-hand
  side ends in `Rhs`), one error sign, and a named `radialTarget` interface.
  Results are unchanged except for that sign.
  - `coa.filter.propagate` -> `coa.filter.stateCovarianceRhs`
  - `coa.tether.correction` -> `coa.tether.pulsatingTetherAccel`; its input
    checks raise `MATLAB:pulsatingTetherAccel:` ids (was `MATLAB:correction:`)
  - `coa.meas.pulsatingMeasurementModels` -> `coa.meas.pulsatingModels`
  - `coa.shooting.homotopyDynamics` -> `coa.shooting.homotopyRhs`
  - internal `coa.sim.internal` helpers: `filterDerivative` -> `filterRhs`,
    `truthDerivative` -> `truthRhs`, `truthDynamicsFunction` ->
    `truthRhsFunction`
  - `coa.orbit.massRatio(force)` -> `coa.orbit.massRatioFromGm(force)`, and
    `coa.orbit.earthMoonMassRatio()` -> `coa.orbit.jplMassRatio()`
  - every estimation error is truth minus estimate: `position_error` and
    `velocity_error` in `coa.sim.runFilter`'s history were estimate minus truth
    and change sign (Monte Carlo errors already had this sign). A new
    `FilterRunTest` test fails if either flips
  - `coa.tether.radialTarget(relative, frame, reference)` takes the frame and
    reference structs `coa.tether.pulsatingTetherAccel` takes, in place of seven
    scalars, and returns one struct (`desired_accel`, `tether_length`,
    `tether_rate`, `pulsating_length`, `pulsating_rate`, `direction`) in place
    of six outputs. Its struct fields must be doubles (scalars of other numeric
    types used to be converted), and a nonscalar or empty one raises
    `mustBeScalarOrEmpty` or `mustBeNonempty`, not the arguments block's size
    error
- Tests that gave both `RelTol` and `AbsTol` (which passes when either holds)
  use `RelTol` alone for nonzero values, and covariance, gain and Jacobian-block
  checks scale `AbsTol` by the matrix's norm: `FilterRunTest`'s 1e-14 on
  variances near 1e-7 checked little. Touched: `EkfUpdateTest`, `FilterRunTest`,
  `TetheredThreeBodyEkfPropagationCovarianceTest`,
  `EphemerisPulsatingAccelerationTest`, `EphemerisSetupTest`.
- The 13 test files that compare an analytic Jacobian with
  `centralDifferenceJacobian` take their tolerance from the new
  `tests/support/centralDifferenceTolerance`, derived from the step, the size of
  f and its third derivative, and the evaluation noise (eps, or the reference
  ODE tolerance), instead of fixed 1e-9 to 1e-5 values with `RelTol` beside
  them; `verifyCentralDifferenceJacobian` runs the comparison. The tolerances
  are about 1e-10 to 1e-7, with observed errors at most a quarter of them.
  `tests/unit/support/CentralDifferenceToleranceTest` checks the bound on `sin`
  and that a Jacobian off by one part in a million fails. The 1e-13 reference
  ODE tolerance is one `tests/support/referenceOdeTolerance`.
  `centralDifferenceJacobian` now always takes its `"step"`. The Lyapunov check
  scales its tolerance by the covariance's norm.
- `coa.orbit.correctHalo`, `coa.shooting.discretizeReference` and
  `coa.shooting.propagateSegment` name their ODE tolerances and say why each
  sits where it does. Values are unchanged.
- The payload's backward rendezvous leg (`propagateSingleBody`) integrates at
  the truth tolerances (RelTol 1e-10, AbsTol 1e-12, was 1e-10 for both), from
  one `coa.sim.internal.truth.odeOptions` that `propagateTruth` shares, so the
  payload meets the catch as accurately as the truth is integrated.
- The six standalone ephemeris-halo demos (`circularContinuationDemo`,
  `haloCorrectionDemo`, `homotopySegmentDemo`, `lunarApsidesDemo`,
  `pseudoArclengthDemo`, `referenceContinuityDemo`) and
  `tetherAccelerationComparison` follow the `coa.figures` contract: each sets
  `plot_modes` (all `"show"`, as before) and a new
  `runs/<experiment>/<timestamp>` output folder near its top, so any figure can
  be saved. Their two- and three-series colors come from `coa.figures.palette`.
- `tetherHaloDemo` and `tetherSpringDamperAccelDemo` follow the `coa.figures`
  contract: `plot_modes` (in the script and in `demoConfig`) and a new
  `runs/tether_dynamics/<timestamp>` output folder. `tetherHaloDemo` no longer
  writes PDFs into `experiments/tether_dynamics/figures/` (its `save_figures`
  flag is gone; set a mode to `"save"` or `"both"` for vector PDFs), and
  `demoConfig`'s `show_plots` gives way to per-plot modes. The halo plots take
  `options` and return nothing; `styleAxes` and `plots.exportFigures` are gone,
  and their colors come from `coa.figures.palette`.
- `coa.figures.style` sets the light theme, so experiment figures stay legible
  where MATLAB draws in a dark theme (its ink-colored legends were unreadable
  there).
- One figure contract in `coa.figures`: experiment options carry `plot_modes`
  and `output_folder`, a new `runs/<experiment>/<timestamp>` folder from
  `coa.figures.outputFolder`. `coa.figures.finish(fig, options, key)` (was
  `finish(fig, mode, files)`) applies `coa.figures.style`, the quasi-halo demo's
  9-point Arial publication style, to every figure, then writes saved figures as
  png at 150 dpi unless `options.plot_formats` or `options.plot_resolution` say
  otherwise, creating the folder. The quasi-halo colorblind-safe palette is now
  `coa.figures.palette`. The tether filter demo saves to
  `runs/tether_filter/<timestamp>` (was `runs/tetherFilterDemo`) and drops
  `plot_output_folder`, `plot_file_format`, `plot_resolution` and
  `preparePlotOutput`; the quasi-halo demo (fig and 600 dpi png) and the
  ephemeris-halo homotopy (png at 300 dpi and pdf) set their formats in their
  options, and lose their own finishing helpers and styles. Plots of three
  series take the palette's colors.
- The local DE440 configuration moves to `config/ephemeris-truth-config.json`
  (its tracked template to `config/ephemeris-truth-config.example.json`), and
  `coa.sim.ephemerisConfigPath()` is the one place that names it; the six
  experiments that hard-coded `experiments/tether_filter/` call it. Move an
  existing local copy from `experiments/tether_filter/` to `config/`.
- `coa.figures.checkModes(plot_modes, expected_keys)` also checks the plot
  names: an unknown or missing key fails with
  `coa:figures:checkModes:PlotModeKeys`. The tether filter demo, the quasi-halo
  demo and the ephemeris-halo homotopy pass their default options' keys;
  `preparePlotOutput`'s own key list and check are gone.
- `ephemerisHaloSupport.runExperiment` is now `runWithFailureReport` and
  `runPerigee` is now `runPerigeeHomotopy`, naming what each does; their error
  IDs follow. The error IDs of the moved experiment helpers give their full
  package path: `ephemerisHaloSupport:plots:plotContinuationStep:*`,
  `ephemerisHaloSupport:reports:writeReport:*` and `:writeFailureReport:*`.
  `tetherFilterDemo:PlotModeKeys` is now `coa:figures:checkModes:PlotModeKeys`.
- The four experiment support packages share one layout: figures in `+plots`,
  printed or written reports in `+reports`, and configuration, compute and run
  helpers at the top. `tetherDynamicsSupport` drops its `+halo` and
  `+springDamper` subpackages (`demoConfig`, `makeProblem`, `runCases` and
  `theoryError` move to the top, `printComparison` to `+reports`), and
  `tetherHaloDemo`'s local `tetherDynamics` becomes
  `tetherDynamicsSupport.haloTetherRhs`. `ephemerisHaloSupport.output` splits
  into `.plots` (`plotContinuationStep`, `plotHomotopy`) and `.reports`
  (`writeReport`, `writeFailureReport`); `tetherQuasiHaloSupport`'s plots and
  figure helpers move to `.plots`. Behavior is unchanged.
- `+tetherFilterDemoSupport` is now `+tetherFilterSupport`, like its
  `<folder>Support` siblings; call its helpers as `tetherFilterSupport.<name>`.
- `TetheredThreeBodyEkfPropagationStateTest` checks that covariance propagation
  fails without `common_acceleration_psd` too, as it does for the other three
  PSDs.
- Plot tests track their figures with `existing = watchFigures(tc)`, which
  registers the teardown that closes new figures, and `newFigures(existing)`;
  they replace `closeNewFigures` and the bookkeeping pasted into seven tests.
  `PlotPredictionHistoryTest`'s "off" test now closes any figure it opens.
- `CorrectHaloTest`, `DiscretizeReferenceTest` and `EphemerisHaloSupportTest`
  integrate their plain-CR3BP reference with the shared
  `tests/support/cr3bpReferenceSolution` (one 1e-13 tolerance, with its reason),
  which replaces `tests/reference/cr3bpDerivative` and the three pasted `ode113`
  setups.
- The two `tetheredThreeBodyEkfPropagation` reference tests call it directly
  with a model struct from `testInputs.tetheredEkfInputs().model`; the
  `tests/support/tetheredEkf` wrapper, which took five positional inputs and an
  optional noise struct, is gone.
- `pseudoArclengthDemo` puts `tests/support` on the path and uses
  `toys.foldToy`, dropping its own copy of the fold toy: demos may use
  `tests/support`, as `circularContinuationDemo` already did. Output is
  unchanged.
- The continuation test toys `foldToy` and `linearToy` moved into
  `tests/support/+toys`; tests pass them as `@toys.foldToy` and
  `@toys.linearToy`.
- Test fixtures `circularEphemerisInputs`, `syntheticEphemerisInputs`,
  `syntheticScenarioInputs` and `tetheredEkfInputs` moved into
  `tests/support/+testInputs`; tests and `circularContinuationDemo` call them as
  `testInputs.<name>`.
- `scripts/test_report.py` is now `scripts/html_report.py`, so its name no
  longer looks like a test to pytest; `pytest.ini`, which kept pytest away from
  it, is gone. Run the report with `python scripts/html_report.py`; its guide is
  now `docs/guides/html_report.md`.
- The help of every `tetherFilterDemoSupport` helper, and of
  `ephemerisHaloSupport.output.plotContinuationStep`, starts with its fully
  qualified usage line.
- The help of eighteen `coa.sim.internal` helpers now starts with its fully
  qualified usage line and gives its inputs' and outputs' sizes.
- Twelve functions that had no input validation get `arguments` blocks: nine
  `coa.shooting.internal` helpers, `coa.sim.internal.truth.rendezvousState`,
  `coa.figures.create` and `coa.figures.writesFiles`. A wrong size or type now
  fails at the call with MATLAB's validation error.
- `coa.util.stateLength()` holds the 18 elements of the three-body filter state;
  the filter tolerances, covariance unpacking, prediction history, Monte Carlo
  arrays, initial-state draw, NEES blocks and measurement Jacobians read it
  instead of typing 18, 324 or 342. Values are unchanged.
- `coa.shooting.internal.variableLayout(count)` holds where every patch state,
  duration and free epoch sits in the packed shooting variables, and every
  segment's defect rows in the continuity constraints. It replaces
  `coa.shooting.internal.epochColumn` and the index arithmetic copied in
  `continuityConstraints`, `leastChangeWeights`, `unpackVariables`,
  `continueHomotopy`, `referenceContinuityDemo` and the tests' reference helper
  `continuityRowCount`. Results are unchanged.
- One sensor table (`toolbox/+coa/+meas/private/sensorTable.m`) holds each
  sensor group's name, label and observations, with each observation's row count
  and whether its rows are angles. `coa.meas.sensorNames`, `coa.meas.groups` and
  `coa.meas.models` all read it, so a new group is added in one place; the
  `coa:meas:models:GroupSizeMismatch` guard, which caught a table edit not
  mirrored in `groups`, is gone. The table is built once per session, which
  makes `coa.meas.models` slightly faster. Results are unchanged.
- The filter finds the angular measurement rows once per run instead of at every
  update: `coa.sim.internal.estimate.measurementUpdate` takes a `sensing` struct
  (`covariances`, `angle_rows`) in place of the covariances alone. Results are
  unchanged.
- The simulated observation of eq:pf-simulated-measurement (truth measurement
  plus noise drawn from the run's stream) has its own internal helper and test,
  `coa.sim.internal.estimate.simulateObservation`. Results are unchanged.
- The internal `filterDynamicsFunction`, a one-line closure over
  `filterDerivative`, is folded into `coa.sim.internal.estimate.filterPass`.
- `coa.util.integrateToEnd` runs ode113 and errors with
  `coa:util:integrateToEnd:IncompletePropagation` when the solver stops before
  the end of its span. The filter, truth, single-body, quasi-halo and
  homotopy-segment propagations all use it, so each raises that one id (was
  `coa:sim:internal:propagateFilter:IncompletePropagation`,
  `coa:sim:internal:propagateTruth:IncompleteTruthPropagation`,
  `coa:sim:internal:propagateSingleBody:IncompletePropagation`,
  `coa:sim:quasiHaloReference:IncompletePropagation` and
  `coa:shooting:propagateSegment:IncompletePropagation`). The internal
  `propagateFilter`, which only repeated it, is deleted.
- The ephemeris-halo experiments call `coa.util.integrateToEnd`, which replaces
  `ephemerisHaloSupport.integrateToEnd`; an early stop there now raises
  `coa:util:integrateToEnd:IncompletePropagation` (was
  `ephemerisHaloSupport:integrateToEnd:IncompletePropagation`).
- `coa.filter.processNoise` places its noise shapes with
  `coa.util.velocityRows`, and `tetherHaloDemo` and the spring-damper demo's
  `runCases` split and join their 12-element tether states with
  `coa.util.splitState` and `joinState`, instead of hand-written index ranges.
  Results are unchanged.
- **Breaking:** `coa.filter.processNoise` requires `common_acceleration_psd`
  like the other three PSDs (set it to 0 to turn the common channel off); it was
  optional there but required by `coa.filter.propagate`, which no longer checks
  it twice. A negative value now raises
  `MATLAB:processNoise:expectedNonnegative` from `coa.filter.propagate` too.
  Results are unchanged.
- The payload's backward rendezvous leg calls
  `emframe.dynamics.pulsatingRotating` directly; the internal
  `singleBodyDerivative` and `singleBodyFunction`, which only repeated it, are
  deleted. Results are unchanged.
- `buildtool` stops at its setup step with "The emframe submodule is missing ...
  Run: git submodule update --init --recursive" in a clone made without
  `--recurse-submodules`, instead of failing later in the tests with no word of
  the cause.
- The Monte Carlo minute axis, the default spin rate, the final measurement
  margin and the homotopy progress lines read the 60 s per minute from
  `coa.util.secondsPerMinute` too. Values are unchanged.
- `tetherHaloDemo`'s endpoint and tether-geometry legends spell out
  "Counterweight" and "Catch mechanism" (were "CW" and "CM", which read as
  center of mass), and a comment that called cm the center of mass is fixed.
- README, CLAUDE.md and `toolbox.md` name every `experiments/ephemeris_halo`
  entry point; `haloCorrectionDemo`, `homotopySegmentDemo` and
  `referenceContinuityDemo` were described nowhere.
- `coa.sim.ScenarioConfig.halo_state`'s comment says it is the tether
  center-of-mass state at scenario time 0, which is how it is used (it said "at
  rendezvous", which is the end of the scenario).
- Fixed `coa.sim.runMonteCarlo` with `'run_count', 1`: the final-update
  endpoint's `errors` were 18x1 instead of [runs x 18], so the relative-state
  corner plot and report failed on them. Both endpoints are now [runs x 18].
- **Breaking:** `coa.sim.runFilter`, `coa.sim.runMonteCarlo` and
  `coa.sim.perturbInitialState` take a `RandStream` as their first input and
  draw every initial error and all measurement noise from it, never from the
  global stream (Lesson 28). `tetherFilterDemo` makes that stream from
  `demoOptions().random_seed` (1, as before) and prints the seed; its draws are
  the same as with the old `rng(1, 'twister')`.
- The `coding-standards` commit hook runs with `--whole-files`: a finding
  anywhere in a staged code file blocks the commit, not only one on a changed
  line. The repo was swept clean first.
- `scripts/test_report.py --run` and the VS Code "Run tests" task run
  `buildtool clean test` (was `buildtool test`, which can skip an up-to-date run
  and write no new results).
- `docs/derivations/main.tex` links only the two papers it cites with `xr`
  (`ekf-`, `iekf-`); its three placeholder `\input` lines are gone. The unused
  `docs/derivations/validation/checkLagrangianDerivation.m`, which needed the
  Symbolic Math Toolbox, is deleted.
- **Breaking:** `coa.shooting.continuityConstraints` takes the `kktResidual`
  problem struct (`template`, `parameters`, optional `options`) instead of three
  positional arguments, so a custom `constraint_fn` has the signature
  `(variables, epsilon, problem)`. Outputs are unchanged.
- `coa.tether.initialState` and `coa.filter.tetherInitialCovariance` call the
  mass fraction m2 / (m1 + m2) `eta`, like every other tether and filter
  function (was `mass_2_fraction`); `tetherInitialCovariance`'s error message
  names `eta`, its id is unchanged. `ScenarioConfig.mass_2_fraction` keeps its
  name.
- `coa.frame.scales`, `coa.sim.perturbInitialState` and nine `coa.sim.internal`
  helpers check their inputs' sizes and classes with `arguments` blocks. No
  input their callers pass is refused.
- The tether filter's truth-trajectory plot labels the bodies and titles the
  range panel from `options.body_names`, like the other filter plots (was
  "Counterweight (m1)" and so on).
- Tooling: the coding-standards pin moves to each new release; a hook rejects
  leftover merge-conflict markers; ruff now checks `scripts/test_report.py` like
  other code; the VS Code LaTeX default is the biber recipe, which six of the
  seven standalone papers need.
- The `ephem_integrator` submodule points at a commit on emframe's `main`
  (`52046f6`, past v0.4.0) instead of `fc1ef6b`, whose `miss_hit.cfg` differed
  from this repo's. emframe no longer keeps a copy of `scripts/test_report.py`,
  so `SharedToolingTest` compares only `miss_hit.cfg`. Tests that build on
  emframe's fixture call its new name, `peerFixtureInputs`.
- `coa.util.secondsPerHour` holds the 3600 s per hour that the spring-damper
  demo, the default scenario length and the lunar-apsides scan typed out; the
  demo's one-day run reads `coa.util.secondsPerDay`. Values are unchanged.
- `coa.util.secondsPerMinute` holds the 60 s per minute that the filter and
  quasi-halo plots and the acceleration comparison typed out. Values are
  unchanged.
- `coa.util.secondsPerDay` holds the 86400 s per day that the experiments typed
  out for run lengths, ephemeris margins and day axes. Values are unchanged.
- The three experiments with plot modes share one mode set and one helper,
  `coa.figures`: `"off"`, `"show"`, `"save"` (hidden, written, closed) and
  `"both"` (shown and written). `tetherFilterDemo` gains `"both"`; the
  ephemeris-halo homotopy gains `"both"`. All three check their modes before
  running (`coa:figures:checkModes:InvalidMode`, which replaces
  `tetherFilterDemo:PlotModeValue` and
  `ephemerisHaloSupport:plotHomotopy:InvalidMode`) and print each file they
  save. `tetherFilterDemoSupport.plots.newFigure` is gone; a `.pdf`
  `plot_file_format` is now written as vector graphics.
- `coa.sim.parkedPayloadState` returns the scenario's initial tether state with
  the payload parked on body 2. `tetherQuasiHaloDemo` used to build it from
  `coa.sim.internal` helpers, repeating the parking step that `rendezvousState`
  now takes from `coa.sim.internal.initial.parkPayload`.
- `ephemerisHaloSupport.integrateToEnd` runs ode113 and errors when it stops
  early, for both `propagate` and `validateResult`, which each did this. Both
  now raise `ephemerisHaloSupport:integrateToEnd:IncompletePropagation` (was
  `ephemerisHaloSupport:IncompletePropagation` and
  `ephemerisHaloSupport:validateResult:IncompletePropagation`).
- `coa.frame.embInertialStates` converts sampled pulsating states to
  EMB-centered inertial ones, the loop that
  `ephemerisHaloSupport.validateResult` and `runPerigee` each wrote. Values are
  unchanged.
- `coa.shooting.leastChangeWeights` builds the eq:hh-cost weights that
  `coa.shooting.continueHomotopy` and `referenceContinuityDemo` each built.
  `continueHomotopy` loses its `epoch_weight` option, which no caller set; the
  epoch weight stays 1e-3 and `result.options` no longer carries it.
- `tetherHaloDemo` and `tetherSpringDamperAccelDemo` take their Earth-Moon
  scales, tether, halo state and halo period from `coa.sim.ScenarioConfig`
  instead of their own copies, and their mass ratio from the new
  `coa.orbit.earthMoonMassRatio` (JPL's 0.012150585609624, also used by
  `haloCorrectionDemo`). They used the truncated 0.012150585 and, in
  `tetherHaloDemo`, the longer period 2.78261469021996, so their results move in
  about the eighth significant digit.
- `coa.sim.ScenarioConfig.halo_period` holds the CR3BP period of `halo_state`
  (2.78261469), the `coa.orbit.correctHalo` starting guess that five
  ephemeris-halo experiments and four tests each typed out.
- `coa.orbit.massRatio` computes the Earth-Moon mass ratio GM_Moon / (GM_Earth +
  GM_Moon) that `coa.frame.scales` and four experiments each wrote out.
  `compareAccelerations` reads its frame scales from `coa.frame.scales` instead
  of repeating it. Values are unchanged.
- `coa.util.metersPerKilometer` holds the kilometer-to-meter factor that the
  scenario sigmas, process-noise scaling, reported speeds and sensor covariances
  used to type as `1000` or `1e-3`. Values are unchanged.
- `coa.tether.linearReference` builds the linearly growing spring-damper
  reference (eq:pf-reference-length) that `coa.tether.springDamperAccel` and
  `coa.sim.internal.initial.tetherReference` each used to build by hand.
- `coa.filter.initialSigmaFields` lists the six `sigma` fields that
  `coa.filter.tetherInitialCovariance` requires; `ScenarioConfig` and
  `initialCovariance` read the list from it instead of repeating it.
- Git hooks install with one `pre-commit install` (see `docs/guides/HOOKS.md`);
  `.githooks/` and `scripts/install_git_hooks.{sh,ps1}` are gone. An old clone's
  `.git/hooks/*.legacy` copies can be deleted.
- Error ids name the function that raises them:
  `ephemerisHaloSupport.repositoryState` raises
  `ephemerisHaloSupport:repositoryState:GitFailed` (was
  `ephemerisHaloSupport:runPerigee:GitFailed`), and
  `coa.sim.internal.truth.propagateSingleBody` raises
  `coa:sim:internal:propagateSingleBody:IncompletePropagation` (was
  `coa:sim:internal:rendezvousState:PayloadIncomplete`). `rendezvousState`
  propagates the tether with `propagateTruth`, so a tether leg that stops early
  raises `coa:sim:internal:propagateTruth:IncompleteTruthPropagation` (was
  `coa:sim:internal:rendezvousState:TetherIncomplete`).
- The ephemeris-halo homotopy's console line and reports no longer cite plan
  step numbers: a failed run's report says "The perigee run did not pass".
  `tetherFilterDemo` prints the sensors in `config.measurement_sensors` instead
  of "all implemented coa.meas measurement groups".
- `tetherSpringDamperAccelDemo`: `printComparison` takes
  `(config, problem, runs)` and reads omega_n in 1/s from
  `problem.omega_n_per_s`; the early sample count is
  `config.early_sample_count`. The tension-split legend shows the spring and
  damper terms as +k e and +c e_dot, the signs they carry in the tension.
- The test reference `tetheredThreeBodyEkfPropagation` takes
  `(normalized_time, packed_state, model)`, with `mass_2_fraction`,
  `tether_length_rate`, `accel_fn`, `spring_damper` and optional `process_noise`
  as `model` fields, and is split into state and covariance local functions. Its
  outputs are bit-identical.
- `tetherSpringDamperAccelDemo`'s configuration, integration, printed table and
  plots move to
  `experiments/tether_dynamics/+tetherDynamicsSupport/+springDamper`; the script
  only runs them. Settings are now edited in that package's `demoConfig.m`.
  Results and figures are unchanged.
- `tetherHaloDemo`'s plot functions move to
  `experiments/tether_dynamics/+tetherDynamicsSupport/+halo`; the script keeps
  the setup, the propagation and the figure export. Figures are unchanged.
- The ephemeris-halo run metadata now records bare commit hashes when MATLAB on
  Windows runs a checkout in WSL. `ephemerisHaloSupport.repositoryState` (moved
  out of `runPerigee`) drops cmd.exe's UNC-folder warning, which used to land in
  `coa_revision` and `emframe_revision` and mark both checkouts dirty, and lets
  git read a checkout another user owns, which used to stop the run.
- `coa.sim.runMonteCarlo` takes the initial estimate as one struct with fields
  `state`, `covariance` and `factor` (the outputs of
  `coa.sim.makeInitialEstimate`) instead of three arguments. Results are
  unchanged.
- `coa.shooting.pseudoArclength`'s step loop is split into
  `coa.shooting.internal` helpers (`checkedResidual`, `predictStep`,
  `polishLanding`, `judgeStep`) and local functions. Its fixed and adaptive fold
  runs are bit-identical.
- `coa.shooting.pseudoArclength` no longer has the "nonfinite tangent angle
  metric" rejection: valid input cannot reach it, since both tangents are finite
  and unit in the same metric.
- `coa.filter.ekfUpdate` takes `angle_rows` and `max_iterations` as name-value
  options (`"angle_rows", rows, "max_iterations", n`) instead of positional
  arguments. Its update equations move from the help to
  `docs/guides/pulsating_filter_math.md`, section 11. Results are unchanged.
- `ephemerisHaloSupport`'s plot and report writers (`plotContinuationStep`,
  `plotHomotopy`, `writeReport`, `writeFailureReport`) move to
  `ephemerisHaloSupport.output`. Behavior and error IDs are unchanged.
- `tetherFilterDemoSupport`'s plots move to `tetherFilterDemoSupport.plots`
  (with `drawCornerPlot` in its `private/`) and its printed reports to
  `tetherFilterDemoSupport.reports`. Behavior is unchanged.
- `coa.sim.internal` is split by role into `+truth` (truth and single-body
  dynamics, rendezvous), `+estimate` (filter dynamics, filter pass, measurement
  update, process noise), `+initial` (initial states, covariance, tether
  reference) and `+report` (history, endpoints, NEES blocks, reporting frame).
  Error IDs and behavior are unchanged.
- `buildtool quick` runs every test not tagged `Slow`, for normal commits. The
  fourteen tests over a second each (about 53 of the suite's 99 s) carry the
  tag. `buildtool`, `buildtool test` and `./check.sh` still run every test.
- Python tests for `scripts/test_report.py` in `tests/scripts/` (100% branch
  coverage), run by `./check.sh`; they also check that the page keeps its two
  placeholders. `pytest.ini` keeps pytest to `tests/`.
- `scripts/test_report.py` reads its page from the new
  `scripts/test_report_page.html` instead of holding it as a string. The report
  it writes is unchanged.
- Added `experiments/tether_quasi_halo/`: the tether's center of mass starts on
  the saved DE440 quasi-halo at a chosen ET (default the retained perigee), with
  a chosen spin phase about +z (default along rotating +x). The demo propagates
  the truth dynamics and saves `.fig` and 600-dpi PNG figures of the quasi-halo,
  the tether's orbit and spin, and the center-of-mass deviation from the
  quasi-halo; by default (`plot_modes` "both") figures are saved and also shown.
  The new public `coa.sim.quasiHaloReference` evaluates the quasi-halo at any
  time inside it (`QuasiHaloReferenceTest`).
- Added `docs/guides/ephemeris_halo_homotopy.md`, mapping every `eq:hh-*` label
  to its code and tests. `homotopyDynamics` and `kktResidual` help now cite
  `eq:hh-ephemeris-jacobian` and `eq:hh-cost`. The eight-revolution baseline
  replaces the planned eight-epoch sweep.
- Polish of the perigee experiment: one `ephemerisHaloSupport.retainedArc`
  helper for the retained patch range, one support test per helper, comments on
  the new helpers and tests, and the experiment details moved from the README to
  the toolbox guide. No behavior changes.
- `coa.shooting.continueHomotopy` takes `fixed_epoch_index`, which holds one
  free patch epoch at its reference value with an extra constraint
  (eq:hh-epoch-anchor). `coa.shooting.propagateSegment` takes `progress_fn`,
  called with each segment's start and duration, and accepted `pseudoArclength`
  progress events carry the corrected `unknowns`.
- `coa.orbit.ephemerisPulsatingJacobian` (central differences, added earlier on
  this branch) is gone; `coa.shooting.homotopyDynamics` uses the second output
  of `emframe.dynamics.pulsatingRotating`.
- The long halo experiment saves trajectory and patch-defect snapshots for each
  accepted continuation attempt and treats the 1e-3 weighted cost as a reported
  shape benchmark rather than a convergence gate.
- Construct the perigee experiment's CR3BP reference by stacking periodic
  revolutions, checking closure rather than accumulating unstable long-arc
  propagation errors.
- Pinned emframe v0.4.0 and use its analytic pulsating state Jacobian for
  homotopy variational equations.
- Compute the segment start-epoch partial using the flow identity, eliminating
  two shifted integrations per segment. **Breaking:** the `epoch_step` option
  was removed; remove it from saved segment option structs.
- Added a perigee-anchored single-epoch DE440 halo homotopy experiment with
  independent validation, progress output, saved diagnostics and report.
- Tuned that single-epoch experiment using a validated four-segment trial with
  an aggressive direct landing and relaxed corrector tolerances, and added dense
  reference and ballistic-drift visualization.
- Documentation pass over the halo homotopy code: help with sizes, units and
  outputs for `coa.shooting`, `coa.orbit.correctHalo` and
  `coa.frame.lunarApsides`, comments on the packed layouts and step control, and
  a one-line comment on every halo test and demo helper. No code changes.
- `coa.orbit.correctHalo` and the `coa.shooting` correctors and continuation
  (`propagateSegment`, `newtonCorrect`, `pseudoArclength`, `continueHomotopy`)
  take name-value options instead of an options struct. `continueHomotopy` still
  takes `continuation` and `segment` structs.
- The halo demos moved from
  `experiments/{halo_correction, homotopy_segment, lunar_apsides, multiple_shooting}/`
  to `experiments/ephemeris_halo/`, and share one homotopy propagation helper,
  `ephemerisHaloSupport.propagate`.
- `coa.sim.internal.frameScales` is now public as `coa.frame.scales` and also
  returns the mass ratio `mu`.
- Added `coa.frame.lunarApsides` and a synthetic apsis visualization.
- Pseudo-arclength continuation now defaults to adaptive steps with retry
  diagnostics and residual-evaluation counts; select `step_control = 'fixed'`
  for the previous fixed-step behavior.
- Added `coa.shooting.continueHomotopy` and a circular-fixture continuation
  demo, with fixed-step pseudo-arclength and explicit continuation status.
- Documentation pass: every toolbox function, experiment helper and test has
  help with usage, inputs and outputs, and the non-obvious steps are commented.
  The `% IMPL:` tags in `coa.meas` help, which repeated the `Implements` lines,
  are gone (IMPL tags stay in the LaTeX). `ScenarioConfig.tether_direction` help
  now says the vector points from body 2 toward body 1, as
  `coa.tether.initialState` uses it. No code changes.
- Updated the ephem_integrator submodule to emframe 0.3.1, whose
  `prepareScaledDynamics` pads the window end by one ulp;
  `coa.sim.prepareEphemeris` no longer pads it itself.
- **Breaking:** `coa.sim.ScenarioConfig` no longer holds the loaded DE440
  dynamics (`ephemeris_parameters` is gone). Pass `coa.sim.loadEphemeris` output
  as a new `parameters` argument: `makeInitialEstimate(config, parameters)`,
  `propagateScenario(initial_state, config, parameters)`,
  `runFilter(..., config, parameters, ...)` and
  `runMonteCarlo(..., config, parameters, ...)`.
  `reportingStates(time, states, parameters)` takes it in place of `config`.
  Results are bit-identical.
- `coa.tether.springDamperAccel` is now `coa.tether.correction` with a fixed
  frame (separation 1, zero rate and acceleration) instead of a second copy of
  the tension and Jacobian code. Outputs are bit-identical; coincident masses
  now raise `coa:tether:radialTarget:Coincident`.
- Flattened `tetherFilterDemoSupport.analysis` into `tetherFilterDemoSupport`
  (28 files to 18): `runAll` and the innovation and residual wrappers are now
  `tetherFilterDemoSupport.analyzeMonteCarlo`, and one-caller helpers
  (`plotMode`, `plotKeys`, `stateNorm`, `plotErrorMagnitude`, `bodyOf`,
  `stateLabels`) are inlined or local functions. Demo output is unchanged.
- **Breaking:** dropped the package name repeated in function names:
  `coa.tether.tetherFrame`, `tetherInitialState` and `tetherSpringDamperAccel`
  are now `coa.tether.alignedAxes` (not `frame`, which read as the `coa.frame`
  package), `initialState` and `springDamperAccel`;
  `coa.meas.measurementModels`, `measurementGroups` and `measurementCovariances`
  are now `coa.meas.models`, `groups` and `covariances`. Their error identifiers
  follow (e.g. `coa:meas:groups:UnknownSensor`). Behavior is unchanged.
- `coa.meas.models` builds each sensor group from a table of observation
  primitives instead of one branch per sensor, and `coa.sim.runFilter` and
  `runMonteCarlo` share one EKF pass (`coa.sim.internal.filterPass`). Outputs
  are bit-identical.
- `docs/derivations/main.tex` links the seven standalone papers with `xr`
  (prefixes `ekf-`, `iekf-`, `sensors-`, `lagrangian-`, `tethercov-`, `health-`,
  `motivation-`), so `pulsating_filter.tex` cites their equations with `\eqref`
  instead of plain text. Build the papers before `main.tex`. `nomenclature.tex`
  lists the pulsating-filter symbols, and the tests cite the `eq:pf-*` labels
  they exercise.
- Folded `coa.sim`'s two `private/` folders into `coa.sim.internal`
  (`makeEndpoint`, `neesBlocks`, `filterDerivative`, `truthDerivative`,
  `singleBodyDerivative`, `propagateSingleBody`, `pulsatingTetherState`,
  `tetherReference`), so coa hides helpers only with `+internal`, like emframe.
  Behavior is unchanged.
- Ported the pulsating-filter mathematics from
  `docs/guides/pulsating_filter_math.md` to
  `docs/derivations/pulsating_filter.tex` (input from `main.tex`), which is now
  the single source of truth. Its 68 equations carry `eq:pf-*` labels and
  `% IMPL:` lines; the implementing functions cite the labels in their help, and
  the Markdown guide is now an equation-to-code map.
- Moved `test_results/test_report.py` to `scripts/test_report.py`, identical to
  emframe's copy; `test_results/` is now fully git-ignored. `SharedToolingTest`
  fails if `scripts/test_report.py` or `miss_hit.cfg` drifts from the
  submodule's copy.
- Added `coa.util.splitState` / `joinState` (3xN per-body positions and
  velocities for any `[r1..rN; v1..vN]` state) and
  `coa.filter.packStateCovariance` / `unpackStateCovariance` (replaces
  `unpackCovariance`); the tether-state shuffles and filter loops use them
  instead of hand-written index ranges.
- `coa.sim` exposes only its entry points (`ScenarioConfig`, `loadEphemeris`,
  `prepareEphemeris`, `makeInitialEstimate`, `perturbInitialState`,
  `propagateScenario`, `runFilter`, `runMonteCarlo`, `reportingStates`). The
  helpers they use moved to `coa.sim.internal`, with error IDs
  `coa:sim:internal:*`.
- Bumped `external/ephem_integrator` to `v0.3.0`. The rotating \<-> pulsating
  state and acceleration maps moved to `emframe.orbit` (`rotatingToPulsating`,
  `pulsatingToRotating`, `rotatingToPulsatingAcceleration`,
  `pulsatingToRotatingAcceleration`); the four `coa.frame` copies are gone.
  `coa.frame.pulsatingFrameScales` takes the separation from
  `emframe.orbit.earthMoonSeparation`, so a zero separation raises
  `emframe:orbit:earthMoonSeparation:ZeroSeparation`. `coa.sim.loadEphemeris`
  reads the files through `emframe.de440.load`; its configuration errors are now
  `emframe:de440:readSettings:*`. emframe's struct fields are snake_case
  (`moon_gm`, `earth_gm`, `constant_values`, ...).
- Bumped `external/ephem_integrator` to release `v0.2.0` and moved to its new
  names: `emframe.de440.readAscii` and `emframe.de440.constants` (were
  `emframe.interp.readDe440Ascii` and `de440Constants`), and
  `emframe.dynamics.embRotating` and `pulsatingRotating` (were
  `emframe.embRotatingDerivative` and `pulsatingRotatingDerivative`).
- Shortened the README to an overview and quick start; its sections moved to
  `docs/guides/toolbox.md`, `ephemeris_setup.md`, `test_report.md` and
  `developer_setup.md`.
- Gathered the documentation into one tree: LaTeX in `docs/derivations/` (was
  `derivations/`), Markdown guides in `docs/guides/`, and the Aaron Liao
  recommendations in `docs/notes/110226_aaron_liao_recommendations.txt`.
- Moved `examples/tetherHaloDemo.m` and `examples/tetherSpringDamperAccelDemo.m`
  to `experiments/tether_dynamics/`; `examples/` is gone.
- The pulsating velocity is now `v = d(rho)/dt` (`d(rho)/d(tau)` in solver
  units), the convention of `emframe.pulsatingRotatingDerivative`, instead of
  `u = d(rho)/d(lambda)`. The `coa.frame` state and acceleration maps and
  `pulsatingThreeBodyJacobian` drop their Kepler-rate arguments,
  `coa.tether.radialTarget` drops `rate`, and `coa.tether.correction` and
  `coa.tether.threeBodyRhs` no longer use `frame.rate` or `frame.rate_dot`.
  `coa.orbit.ephemerisPulsatingAcceleration` returns the `emframe` acceleration
  directly. The new `coa.orbit.pulsatingCr3bp` is the filter's CR3BP model,
  rewritten exactly from Kepler-scaled time; the filter and truth models are
  mathematically unchanged, so results change only at the level of integration
  error.
- Fixed `coa.sim.loadEphemeris`, which called `prepareEphemeris` without its
  package name after the move to package functions; a test now runs the loader
  end to end with a stub DE440 reader.
- Sensors are selected by name instead of a bit mask:
  `coa.meas.measurementModels(state, sensors, meas_covs)`,
  `coa.meas.pulsatingMeasurementModels` and `coa.meas.measurementGroups` take a
  string array such as `["dsn_range", "crosslink_range"]` (default: all), and
  `ScenarioConfig.measurement_mask` is now `measurement_sensors`. The new
  `coa.meas.sensorNames()` lists the eight names in stacked order, which is
  unchanged. `measurementGroups` returns `name`, `label` and `rows`, and an
  unknown name raises `coa:meas:measurementGroups:UnknownSensor`.
- Renamed the pulsating functions: `pulsatingTetheredThreeBodyEkfPropagation` is
  now `coa.filter.propagate`, `tetheredThreeBodyProcessNoise` is
  `coa.filter.processNoise`, `pulsatingTetheredThreeBodyRhs` is
  `coa.tether.threeBodyRhs`, `pulsatingTetherAccel` is `coa.tether.correction`,
  and `pulsatingTetherRadialTarget` is `coa.tether.radialTarget`. Their error
  IDs follow the new names. Behavior is unchanged.
- Removed the rigid tether model: `coa.tether.tetherAccel`, its test, and the
  halo demo's `use_spring_damper` option. The spring-damper is the only tether
  model; the rigid derivation stays in `derivations/lagrangian_based.tex`.
- Moved the fixed-scale `coa.filter.tetheredThreeBodyEkfPropagation`, used only
  by tests, to `tests/reference/tetheredThreeBodyEkfPropagation`. Its
  spring-damper argument is now required and comes before `process_noise`.
- Added the validated `coa.sim.ScenarioConfig` class, which replaces the demo's
  `scenarioConfig` and `demoConfig` structs. Its properties have units and
  defaults; `duration`, `measurement_times`, `spring_damper` and `process_noise`
  are derived unless set. Set `duration_s`, not `duration`. Every `coa.sim`
  function that takes a config now requires a `ScenarioConfig`; the
  `validateConfig` check and its `SpringDamperRequired` error are gone. Monte
  Carlo and plot settings moved to `tetherFilterDemoSupport.demoOptions`:
  `coa.sim.runFilter` takes `'samples_per_interval'` and `coa.sim.runMonteCarlo`
  takes `'run_count'` and `'nees_confidence'`, and the demo plotting functions
  take an `options` argument.
- The demo's `Visualization` and `PlotOutput` static classes are now
  `tetherFilterDemoSupport` functions (`reportFilterRun`,
  `plotPredictionHistory`, `plotTruthTrajectory`, `preparePlotOutput`,
  `plotMode`, `newFigure`, `finishFigure`).
- Replaced the static classes `coa.sim.Scenario`, `PulsatingScenario`, `Filter`,
  `MonteCarlo`, `Coordinates` and `Ephemeris` with plain package functions, e.g.
  `coa.sim.makeInitialEstimate`, `coa.sim.runFilter`. Renamed:
  `Ephemeris.loadParameters` to `coa.sim.loadEphemeris`,
  `Ephemeris.prepareParameters` to `coa.sim.prepareEphemeris`, and
  `Filter.propagate` to `coa.sim.propagateFilter`. Internal helpers moved to
  `coa.sim` private functions. Error IDs now name the function, e.g.
  `coa:sim:loadEphemeris:MissingConfig`.
- Split the demo's `tetherFilterDemoSupport.Analysis` class into one function
  per report or plot in `tetherFilterDemoSupport.analysis`;
  `analysis.runAll(monte_carlo, config)` replaces
  `Analysis.runMonteCarloAnalyses(Analysis.monteCarloAnalyses(), ...)`.
- Added `coa.util.positionRows`, `coa.util.velocityRows` and
  `coa.util.bodyRows`, which name the rows of the 18-element three-body state;
  the toolbox, demo and tests use them instead of index arithmetic. The demo
  config no longer has `position_rows` and `velocity_rows`.
- Split `coa.orbit`: the tether functions (`tetherAccel`,
  `tetherSpringDamperAccel`, `tetherFrame`, `tetherInitialState`,
  `pulsatingTetherAccel`, `pulsatingTetherRadialTarget`,
  `pulsatingTetheredThreeBodyRhs`) move to `coa.tether`, and the filter
  propagation functions (`tetheredThreeBodyEkfPropagation`,
  `tetheredThreeBodyProcessNoise`, `pulsatingTetheredThreeBodyEkfPropagation`)
  move to `coa.filter`. Their error IDs follow the new package names.
  `coa.orbit` keeps `cr3bp` and `ephemerisPulsatingAcceleration`.
- Moved the demo's `Scenario`, `PulsatingScenario`, `Filter`, `MonteCarlo`,
  `Coordinates` and `Ephemeris` classes from `tetherFilterDemoSupport` into the
  toolbox as `coa.sim.*`; their error IDs now start with `coa:sim:`. Moved
  `tetherFilterDemo.m`, `tetherAccelerationComparison.m`, the DE440 config
  template and the remaining `+tetherFilterDemoSupport` helpers (configuration,
  analysis, plotting, acceleration comparison) to `experiments/tether_filter/`.
  The local `ephemeris-truth-config.json` now belongs in that folder. Demo plots
  are still saved to `runs/tetherFilterDemo`.
- `tetherFilterDemo` now always uses pulsating-frame ephemeris truth and the
  pulsating CR3BP filter. Removed the CR3BP-truth and fixed-scale ephemeris
  options (`truth_model`, `ephemeris_frame` and `mu` in `scenarioConfig`,
  `Coordinates.isPulsating`, `tetherFilterDemoSupport.ephemerisTruthDynamics`,
  and the routing methods of `Scenario`); callers use `PulsatingScenario`
  directly. `demoConfig` now sets the calibrated process noise. The demo's
  output is unchanged. The options remain at Git tag `pre-reorganization`; the
  tests keep the pulsating-versus-fixed-frame cross-checks with local reference
  helpers.
- Removed `examples/tetherFilterComparison.m` and
  `tetherFilterDemoSupport.compareFilters`, the matched pulsating, fixed-scale
  and CR3BP filter comparison. They remain at Git tag `pre-reorganization`;
  `docs/pulsating_filter_math.md` section 13 keeps the recorded results.
- `examples/tetherAccelerationComparison.m` now propagates the demo's default
  pulsating-frame ephemeris truth and maps it to fixed-scale rotating
  coordinates before comparing accelerations, instead of propagating fixed-scale
  ephemeris truth. The two truth trajectories differ by about 1 cm in position
  at integration tolerance; the acceleration mismatches change by less than
  1e-12 m/s^2, and the printed table is unchanged.
- Removed `examples/tetherCovarianceDemo.m` and `examples/earthOrbitWithSTM.m`.
  Both remain available at Git tag `pre-reorganization`.
- `tetherFilterDemoSupport.Ephemeris.loadParameters` falls back to the
  `EMFRAME_DE440_HEADER` and `EMFRAME_DE440_ASCII` environment variables when
  the local JSON configuration file does not exist. The file still wins when
  both are set.
- Bumped `external/ephem_integrator` to its reorganized layout: the force model
  is now the public `emframe.makeForceModel` (was
  `emframe.internal.makeForceModel`, same arguments and error IDs), and
  `tetherFilterDemoSupport.Ephemeris` and its tests call it there.
- `tetherFilterDemoSupport.Ephemeris.prepareParameters` takes the DE header GMs
  from `emframe.interp.de440Constants` (submodule bumped to that commit). A
  missing header constant now raises `emframe:validation:MissingDeConstant`.
- `tetherFilterDemoSupport.Ephemeris.prepareParameters` pads the prepared window
  end by one ulp. Before, a run length that is not exact at ET magnitude (for
  example 3600.1 s) left the final solver time just outside the window and the
  demo stopped with `PreparedOutOfCoverage`.
- `derivations/paper_motivation.tex`: the study-model paragraph now follows the
  2026-11-24 code plan (ephemeris gravity in the pulsating rotating frame,
  ballistic L1 quasi-halo for the tether center of mass, sensors with realistic
  sampling, raw measurement types and time-correlated noise) instead of the
  CR3BP halo setup.
- `derivations/ekf_health_diagnostics.tex`: new subsection on
  uncertainty-weighted LinCov fidelity checks (Kulik, Hastings & LeGrand 2025)
  and how to apply them to measurement gaps, measurement models and
  observability-vs-nonlinearity failures.
- `tetherFilterDemo` defaults to fixed-scale ephemeris truth in instantaneous
  Earth-Moon rotating axes, with a CR3BP filter in the same axes. CR3BP truth
  remains selectable. The ephemeris model uses the default 11 attractors and
  solar 1PN, configured from local DE440 ASCII files. The initial tether spin
  accounts for the instantaneous frame rate.
- Documented the ephemeris truth and CR3BP filter frame contract, initial spin,
  and observed consistency limitations in the demo and EKF derivation.
- `coa.orbit.tetherAccel`, `tetherSpringDamperAccel`, and
  `tetheredThreeBodyEkfPropagation` now use acceleration callbacks with
  signature `accel_fn(time, state)`. `tetherAccel` now takes time as its first
  argument; covariance propagation still requires state Jacobians.
- `derivations/ekf_equations.tex`: the sensor table now follows
  `coa.meas.measurementModels`. Sensors are grouped and ordered by mask bit,
  with each group's bit, mask value and row count, and each sensor's stacked
  rows and nominal noise from `coa.meas.measurementCovariances`. Crosslink rows
  are renumbered to the code's order (13-14 range, 15-16 Doppler) and use its
  vectors, `r2 - r3` and `r2 - r1`. The unimplemented accelerometer candidates
  (old rows 20-22) are removed. Code comments and README updated to match.
- Initial repository structure, build file, and local Git hooks.
- Added `coa.filter.ekfUpdate`, a reusable observation-driven Joseph-form EKF
  measurement update, extracted from `examples/tetherFilterDemo.m` (which now
  generates its synthetic observations separately and calls it).
- `coa.filter.ekfUpdate` accepts an optional `max_iterations` for an iterated
  EKF update (default 1, the ordinary update); `tetherFilterDemo` uses 5.
- `examples/tetherFilterDemo.m`: each plot can now be set to `"off"`, `"save"`
  (export to file and close) or `"show"` via `config.plot_modes`; saved files go
  to `config.plot_output_folder`.
- Added `coa.orbit.tetherSpringDamperAccel`, a states-only spring-damper tether
  acceleration that drives the m1-m2 separation to `L(t) = L_0 + Ldot * t`, and
  `examples/tetherSpringDamperAccelDemo.m`, which compares a critically damped
  tether (`c = 2*sqrt(k)`) against one with no spring or damper over a one-day
  CR3BP integration starting from a broken length constraint, for several Ldot.
  Figures cover length and rate error against the exact theory, tension and its
  feedback split, trajectory/spin divergence, geometry, and solver cost.
  `tetherSpringDamperAccel` also returns Jacobians
  (`[a, da_dp, da_dv, tension]`), and
  `coa.orbit.tetheredThreeBodyEkfPropagation` accepts an optional
  `spring_damper` struct (`initial_length`, `stiffness`, `damping`) to use it in
  place of the rigid `tetherAccel`. `examples/tetherHaloDemo.m` now uses the
  critically damped spring-damper by default (`use_spring_damper = false`
  restores the rigid constraint). `examples/tetherCovarianceDemo.m` now uses the
  spring-damper tether with a COM/relative initial covariance
  (`coa.filter.tetherInitialCovariance`), checks it against the rigid tether,
  and compares the linear covariance (including spin phase) with a Monte Carlo
  run, for zero and nonzero (reel in/out) length rates.
