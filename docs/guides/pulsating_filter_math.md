# Pulsating-filter math: equation-to-code map

The mathematics of the ephemeris-truth, Earth-Moon-filter path in
[`tetherFilterDemo.m`](../../experiments/tether_filter/tetherFilterDemo.m) is
derived in
[`docs/derivations/pulsating_filter.tex`](../derivations/pulsating_filter.tex),
which is the single source of truth. Build it in `docs/derivations/`: first the
standalone papers it cites (`latexmk -pdf ekf_equations.tex` and
`iekf_notes.tex`; `main.tex` links both with the `xr` package, which reads their
`.aux` files), then `latexmk -pdf main.tex`. To build in VS Code instead, see
[Building the derivations](developer_setup.md#building-the-derivations).

Where a row names a public function and one in an `internal` package, the math
is in the internal one, which checks no inputs. The public function checks its
inputs and calls it; the filter's own rate function,
[`coa.sim.internal.estimate.filterRate`](../../toolbox/+coa/+sim/+internal/+estimate/filterRate.m),
calls the internal functions directly at every step, with settings that
`coa.sim.internal.estimate.filterModel` checked once.

This page maps each equation label to the code that implements it; the `% IMPL:`
lines in the LaTeX name the same files.
[`CLAUDE.md`](../../CLAUDE.md#derivation--code-traceability) gives the rule that
links equations, code and tests.

Equations with no implementation listed are definitions or identities used in
the derivation.

## 1. Notation and state

| Label               | Implementation |
| ------------------- | -------------- |
| `eq:pf-solver-time` | —              |
| `eq:pf-state`       | —              |

## 2. Earth--Moon frame and pulsation

### 2.1 Ephemeris axes

| Label                          | Implementation                                                                                                                                                                                                                             |
| ------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `eq:pf-frame-axes`             | [`emframe.orbit.earthMoonBasis`](../../external/ephem_integrator/toolbox/+emframe/+orbit/earthMoonBasis.m), [`emframe.orbit.earthMoonFrameKinematics`](../../external/ephem_integrator/toolbox/+emframe/+orbit/earthMoonFrameKinematics.m) |
| `eq:pf-separation-derivatives` | [`emframe.orbit.earthMoonSeparation`](../../external/ephem_integrator/toolbox/+emframe/+orbit/earthMoonSeparation.m)                                                                                                                       |
| `eq:pf-frame-angular-velocity` | [`emframe.orbit.earthMoonFrameKinematics`](../../external/ephem_integrator/toolbox/+emframe/+orbit/earthMoonFrameKinematics.m), [`coa.frame.scales`](../../toolbox/+coa/+frame/scales.m)                                                   |

### 2.2 The Kepler time scale

| Label               | Implementation                                                                                                                                                   |
| ------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-kepler-rate` | [`coa.frame.pulsatingFrameScales`](../../toolbox/+coa/+frame/pulsatingFrameScales.m), [`coa.orbit.massRatioFromGm`](../../toolbox/+coa/+orbit/massRatioFromGm.m) |

### 2.3 Physical and solver-scaled frame quantities

| Label                    | Implementation                                                                                                                                                        |
| ------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-scaled-frame`     | [`coa.frame.scales`](../../toolbox/+coa/+frame/scales.m), [`emframe.prepareScaledDynamics`](../../external/ephem_integrator/toolbox/+emframe/prepareScaledDynamics.m) |
| `eq:pf-scaled-ephemeris` | [`emframe.prepareScaledDynamics`](../../external/ephem_integrator/toolbox/+emframe/prepareScaledDynamics.m)                                                           |

## 3. Coordinate, velocity, and acceleration maps

| Label                              | Implementation                                                                                                                                                                                                                                                                             |
| ---------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `eq:pf-pulsating-state-map`        | [`emframe.orbit.rotatingToPulsating`](../../external/ephem_integrator/toolbox/+emframe/+orbit/rotatingToPulsating.m), [`emframe.orbit.pulsatingToRotating`](../../external/ephem_integrator/toolbox/+emframe/+orbit/pulsatingToRotating.m)                                                 |
| `eq:pf-rotating-to-inertial`       | [`emframe.orbit.pulsatingToEmbInertial`](../../external/ephem_integrator/toolbox/+emframe/+orbit/pulsatingToEmbInertial.m), [`emframe.orbit.embInertialToPulsating`](../../external/ephem_integrator/toolbox/+emframe/+orbit/embInertialToPulsating.m)                                     |
| `eq:pf-pulsating-acceleration-map` | [`emframe.orbit.rotatingToPulsatingAcceleration`](../../external/ephem_integrator/toolbox/+emframe/+orbit/rotatingToPulsatingAcceleration.m), [`emframe.orbit.pulsatingToRotatingAcceleration`](../../external/ephem_integrator/toolbox/+emframe/+orbit/pulsatingToRotatingAcceleration.m) |
| `eq:pf-three-body-jacobian`        | [`coa.frame.pulsatingThreeBodyJacobian`](../../toolbox/+coa/+frame/pulsatingThreeBodyJacobian.m)                                                                                                                                                                                           |

## 4. Free-body acceleration models

### 4.1 Ephemeris truth

| Label                                   | Implementation                                                                                                                                                                                                                   |
| --------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-newtonian-acceleration`          | [`emframe.internal.gravityAcceleration`](../../external/ephem_integrator/toolbox/+emframe/+internal/gravityAcceleration.m)                                                                                                       |
| `eq:pf-solar-1pn`                       | [`emframe.internal.gravityAcceleration`](../../external/ephem_integrator/toolbox/+emframe/+internal/gravityAcceleration.m)                                                                                                       |
| `eq:pf-rotating-ephemeris-acceleration` | [`emframe.dynamics.pulsatingRotating`](../../external/ephem_integrator/toolbox/+emframe/+dynamics/pulsatingRotating.m), [`coa.orbit.ephemerisPulsatingAcceleration`](../../toolbox/+coa/+orbit/ephemerisPulsatingAcceleration.m) |

### 4.2 CR3BP in Kepler-scaled time (halo continuation only)

| Label                      | Implementation                                                           |
| -------------------------- | ------------------------------------------------------------------------ |
| `eq:pf-cr3bp-geometry`     | [`coa.orbit.cr3bp`](../../toolbox/+coa/+orbit/cr3bp.m)                   |
| `eq:pf-cr3bp-acceleration` | [`coa.orbit.cr3bp`](../../toolbox/+coa/+orbit/cr3bp.m)                   |
| `eq:pf-cr3bp-components`   | [`coa.orbit.cr3bp`](../../toolbox/+coa/+orbit/cr3bp.m)                   |
| `eq:pf-cr3bp-jacobian`     | [`coa.orbit.cr3bp`](../../toolbox/+coa/+orbit/cr3bp.m)                   |
| `eq:pf-pulsating-cr3bp`    | [`coa.orbit.pulsatingCr3bp`](../../toolbox/+coa/+orbit/pulsatingCr3bp.m) |

### 4.3 Exact Earth--Moon point-mass model (the filter's)

| Label                           | Implementation                                                                                                                                                                                                                                                                                     |
| ------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-earth-moon-gravity`      | [`coa.orbit.internal.pointMassGravity`](../../toolbox/+coa/+orbit/+internal/pointMassGravity.m)                                                                                                                                                                                                    |
| `eq:pf-earth-moon-acceleration` | [`coa.orbit.pulsatingEarthMoon`](../../toolbox/+coa/+orbit/pulsatingEarthMoon.m), [`coa.orbit.internal.earthMoonFrameTerms`](../../toolbox/+coa/+orbit/+internal/earthMoonFrameTerms.m), [`coa.orbit.internal.earthMoonAcceleration`](../../toolbox/+coa/+orbit/+internal/earthMoonAcceleration.m) |
| `eq:pf-earth-moon-jacobian`     | [`coa.orbit.pulsatingEarthMoon`](../../toolbox/+coa/+orbit/pulsatingEarthMoon.m), [`coa.orbit.internal.earthMoonFrameTerms`](../../toolbox/+coa/+orbit/+internal/earthMoonFrameTerms.m), [`coa.orbit.internal.earthMoonAcceleration`](../../toolbox/+coa/+orbit/+internal/earthMoonAcceleration.m) |

### 4.4 Tether spin in the two models

| Label                     | Implementation                                                                                                       |
| ------------------------- | -------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-spin-conservation` | [`coa.orbit.pulsatingEarthMoon`](../../toolbox/+coa/+orbit/pulsatingEarthMoon.m) keeps it; `FilterRhsTest` checks it |
| `eq:pf-cr3bp-model-error` | — (checked by `PulsatingEarthMoonTest`)                                                                              |

## 5. Tether geometry and radial law

| Label                             | Implementation                                                                                                                                                                                  |
| --------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-tether-geometry`           | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-tether-dimensional-length` | [`coa.tether.radialTarget`](../../toolbox/+coa/+tether/radialTarget.m), [`coa.tether.internal.radialLaw`](../../toolbox/+coa/+tether/+internal/radialLaw.m)                                     |
| `eq:pf-radial-identity`           | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-spring-damper-target`      | [`coa.tether.radialTarget`](../../toolbox/+coa/+tether/radialTarget.m), [`coa.tether.internal.radialLaw`](../../toolbox/+coa/+tether/+internal/radialLaw.m)                                     |
| `eq:pf-pulsating-radial-target`   | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-reference-length`          | [`coa.tether.linearReference`](../../toolbox/+coa/+tether/linearReference.m), [`coa.sim.internal.initial.tetherReference`](../../toolbox/+coa/+sim/+internal/+initial/tetherReference.m)        |
| `eq:pf-scaled-tether`             | [`coa.tether.radialTarget`](../../toolbox/+coa/+tether/radialTarget.m), [`coa.tether.internal.radialLaw`](../../toolbox/+coa/+tether/+internal/radialLaw.m)                                     |

## 6. Central correction and its complete Jacobians

| Label                           | Implementation                                                                                                                                                                                  |
| ------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-tension`                 | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-corrected-accelerations` | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |

### 6.1 Geometry and target derivatives

| Label                             | Implementation                                                                                                                                                                                  |
| --------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-rate-partials`             | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-curvature-partials`        | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-effective-gains`           | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-target-partials`           | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-tension-geometry-partials` | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |

### 6.2 Include free-body partials and assemble endpoint blocks

| Label                       | Implementation                                                                                                                                                                                  |
| --------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-tension-partials`    | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-correction-partials` | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |
| `eq:pf-endpoint-jacobians`  | [`coa.tether.pulsatingTetherAccel`](../../toolbox/+coa/+tether/pulsatingTetherAccel.m), [`coa.tether.internal.tetherAccelerations`](../../toolbox/+coa/+tether/+internal/tetherAccelerations.m) |

## 7. Continuous prediction and its linearization

| Label                    | Implementation                                                                                                                                                        |
| ------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-state-derivative` | [`coa.tether.threeBodyRhs`](../../toolbox/+coa/+tether/threeBodyRhs.m), [`coa.tether.internal.threeBodyRates`](../../toolbox/+coa/+tether/+internal/threeBodyRates.m) |
| `eq:pf-state-jacobian`   | [`coa.tether.threeBodyRhs`](../../toolbox/+coa/+tether/threeBodyRhs.m), [`coa.tether.internal.threeBodyRates`](../../toolbox/+coa/+tether/+internal/threeBodyRates.m) |

## 8. Initialization and initial uncertainty

### 8.1 Tether and payload

| Label                        | Implementation                                                                                                                                                                           |
| ---------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-tether-initial-state` | [`coa.tether.initialState`](../../toolbox/+coa/+tether/initialState.m), [`coa.sim.internal.initial.initialTetherState`](../../toolbox/+coa/+sim/+internal/+initial/initialTetherState.m) |

### 8.2 Initial covariance and sampling factor

| Label                      | Implementation                                                                                                                                                               |
| -------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-initial-error-map`  | [`coa.filter.tetherInitialCovariance`](../../toolbox/+coa/+filter/tetherInitialCovariance.m)                                                                                 |
| `eq:pf-initial-covariance` | [`coa.filter.tetherInitialCovariance`](../../toolbox/+coa/+filter/tetherInitialCovariance.m), [`coa.sim.makeInitialEstimate`](../../toolbox/+coa/+sim/makeInitialEstimate.m) |

## 9. Process noise and covariance propagation

### 9.1 Fixed-scale noise channels

| Label                         | Implementation                                                                                                                                                          |
| ----------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-noise-tether-inputs`   | [`coa.filter.processNoise`](../../toolbox/+coa/+filter/processNoise.m), [`coa.filter.internal.noiseCovariance`](../../toolbox/+coa/+filter/+internal/noiseCovariance.m) |
| `eq:pf-noise-common-inputs`   | [`coa.filter.processNoise`](../../toolbox/+coa/+filter/processNoise.m), [`coa.filter.internal.noiseCovariance`](../../toolbox/+coa/+filter/+internal/noiseCovariance.m) |
| `eq:pf-fixed-scale-diffusion` | [`coa.filter.processNoise`](../../toolbox/+coa/+filter/processNoise.m), [`coa.filter.internal.noiseCovariance`](../../toolbox/+coa/+filter/+internal/noiseCovariance.m) |
| `eq:pf-noise-psd`             | [`coa.filter.processNoise`](../../toolbox/+coa/+filter/processNoise.m), [`coa.filter.internal.noiseCovariance`](../../toolbox/+coa/+filter/+internal/noiseCovariance.m) |

### 9.2 Transform diffusion and propagate covariance

| Label                                   | Implementation                                                                                                                                                                                                                                                                        |
| --------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-covariance-propagation`          | [`coa.filter.stateCovarianceRhs`](../../toolbox/+coa/+filter/stateCovarianceRhs.m), [`coa.filter.internal.covarianceRate`](../../toolbox/+coa/+filter/+internal/covarianceRate.m), [`coa.sim.internal.estimate.filterRate`](../../toolbox/+coa/+sim/+internal/+estimate/filterRate.m) |
| `eq:pf-covariance-propagation-physical` | [`coa.filter.stateCovarianceRhs`](../../toolbox/+coa/+filter/stateCovarianceRhs.m), [`coa.filter.internal.covarianceRate`](../../toolbox/+coa/+filter/+internal/covarianceRate.m)                                                                                                     |
| `eq:pf-velocity-noise-transform`        | [`coa.filter.internal.covarianceRate`](../../toolbox/+coa/+filter/+internal/covarianceRate.m)                                                                                                                                                                                         |
| `eq:pf-transformed-dynamics`            | —                                                                                                                                                                                                                                                                                     |
| `eq:pf-psd-scaling`                     | [`coa.sim.internal.estimate.calibratedProcessNoise`](../../toolbox/+coa/+sim/+internal/+estimate/calibratedProcessNoise.m)                                                                                                                                                            |

### 9.3 Example calibration and its assumptions

| Label                         | Implementation                                                                                                              |
| ----------------------------- | --------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-mismatch-combinations` | [`tetherFilterSupport.calibrateProcessNoise`](../../experiments/tether_filter/+tetherFilterSupport/calibrateProcessNoise.m) |
| `eq:pf-mismatch-rms-tether`   | [`tetherFilterSupport.calibrateProcessNoise`](../../experiments/tether_filter/+tetherFilterSupport/calibrateProcessNoise.m) |
| `eq:pf-mismatch-rms-body`     | [`tetherFilterSupport.calibrateProcessNoise`](../../experiments/tether_filter/+tetherFilterSupport/calibrateProcessNoise.m) |
| `eq:pf-calibrated-psd`        | [`tetherFilterSupport.calibrateProcessNoise`](../../experiments/tether_filter/+tetherFilterSupport/calibrateProcessNoise.m) |
| `eq:pf-tether-noise-floor`    | [`coa.sim.internal.estimate.calibratedProcessNoise`](../../toolbox/+coa/+sim/+internal/+estimate/calibratedProcessNoise.m)  |

### 9.4 Curvature of the tether's error after a long coast

After a long coast the tether's length is known to metres but its direction only
to a fraction of a degree, so the possible relative positions lie on an arc. A
covariance is a flat ellipsoid and misses the arc's bend. These equations derive
the bend to second order and add its second moment to the covariance before
every update and at the end of the scenario.

| Label                            | Implementation                                                                                                                                                                                       |
| -------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-curvature-sagitta`        | —                                                                                                                                                                                                    |
| `eq:pf-tether-coordinates`       | —                                                                                                                                                                                                    |
| `eq:pf-curvature-exact`          | —                                                                                                                                                                                                    |
| `eq:pf-curvature-rotation`       | —                                                                                                                                                                                                    |
| `eq:pf-curvature-first-order`    | —                                                                                                                                                                                                    |
| `eq:pf-tether-coordinate-errors` | [`coa.filter.tetherCurvatureCovariance`](../../toolbox/+coa/+filter/tetherCurvatureCovariance.m)                                                                                                     |
| `eq:pf-curvature-displacement`   | [`coa.filter.tetherCurvatureCovariance`](../../toolbox/+coa/+filter/tetherCurvatureCovariance.m)                                                                                                     |
| `eq:pf-curvature-moment`         | [`coa.filter.tetherCurvatureCovariance`](../../toolbox/+coa/+filter/tetherCurvatureCovariance.m)                                                                                                     |
| `eq:pf-curvature-split`          | [`coa.filter.tetherCurvatureCovariance`](../../toolbox/+coa/+filter/tetherCurvatureCovariance.m), [`coa.sim.internal.estimate.filterPass`](../../toolbox/+coa/+sim/+internal/+estimate/filterPass.m) |

## 10. Measurement model in the pulsating state

| Label                          | Implementation                                                                                                     |
| ------------------------------ | ------------------------------------------------------------------------------------------------------------------ |
| `eq:pf-measurement-chain-rule` | [`coa.meas.pulsatingModels`](../../toolbox/+coa/+meas/pulsatingModels.m)                                           |
| `eq:pf-relative-scaled-state`  | [`coa.meas.pulsatingModels`](../../toolbox/+coa/+meas/pulsatingModels.m)                                           |
| `eq:pf-range-partials`         | [`coa.meas.range`](../../toolbox/+coa/+meas/range.m), [`coa.meas.rangeRate`](../../toolbox/+coa/+meas/rangeRate.m) |

### 10.2 Stacked sensor groups

| Label                          | Implementation                                                                                                             |
| ------------------------------ | -------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-sensor-group-jacobians` | [`coa.meas.models`](../../toolbox/+coa/+meas/models.m), [`coa.meas.evaluatePlan`](../../toolbox/+coa/+meas/evaluatePlan.m) |

### 10.3 Measurement covariance and units

| Label                         | Implementation                                                                                                       |
| ----------------------------- | -------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-simulated-measurement` | [`coa.sim.internal.estimate.simulateObservation`](../../toolbox/+coa/+sim/+internal/+estimate/simulateObservation.m) |

## 11. Discrete iterated EKF update

| Label                  | Implementation                                                   |
| ---------------------- | ---------------------------------------------------------------- |
| `eq:pf-iekf-iteration` | [`coa.filter.ekfUpdate`](../../toolbox/+coa/+filter/ekfUpdate.m) |
| `eq:pf-iekf-stop`      | [`coa.filter.ekfUpdate`](../../toolbox/+coa/+filter/ekfUpdate.m) |
| `eq:pf-joseph-update`  | [`coa.filter.ekfUpdate`](../../toolbox/+coa/+filter/ekfUpdate.m) |

With `H` the measurement Jacobian, `R` the measurement noise covariance and `h`
the measurement model, the single-iteration update is

```text
nu  = z - h(x^-)                            (innovation)
S   = H*P^-*H' + R                          (innovation covariance)
K   = P^-*H'*S^-1                           (gain)
x^+ = x^- + K*nu
P^+ = (I - K*H)*P^-*(I - K*H)' + K*R*K'     (Joseph form)
```

The Joseph form stays symmetric and positive semidefinite under roundoff and for
suboptimal gains; `P^+` is also symmetrized before return. For iterations
`i = 1, 2, ...`, with iterate `eta_1 = x^-`, `H` and `R` are evaluated at
`eta_i` and

```text
nu_i = z - h(eta_i) - H*(x^- - eta_i),   eta_(i+1) = x^- + K*nu_i
```

with `S` and `K` built from that `H`. `x^+` is the last iterate; `P^+` uses the
final `H` and `K`. Iteration stops once `step'*inv(P^-)*step < 1e-6`, a step
below 1e-3 prior standard deviations.

## 12. Reporting, error covariance, and consistency

| Label                         | Implementation                                                                                                                                                                                                         |
| ----------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `eq:pf-reporting-map`         | [`coa.sim.internal.report.reportingJacobian`](../../toolbox/+coa/+sim/+internal/+report/reportingJacobian.m), [`coa.sim.internal.report.reportingUpdate`](../../toolbox/+coa/+sim/+internal/+report/reportingUpdate.m) |
| `eq:pf-dimensional-reporting` | [`coa.sim.reportingStates`](../../toolbox/+coa/+sim/reportingStates.m), [`coa.sim.internal.report.appendPredictionHistory`](../../toolbox/+coa/+sim/+internal/+report/appendPredictionHistory.m)                       |
| `eq:pf-nees`                  | [`coa.filter.computeNees`](../../toolbox/+coa/+filter/computeNees.m)                                                                                                                                                   |
| `eq:pf-anees`                 | [`coa.filter.computeNees`](../../toolbox/+coa/+filter/computeNees.m)                                                                                                                                                   |
| `eq:pf-anees-bounds`          | [`coa.filter.meanChiSquareBounds`](../../toolbox/+coa/+filter/meanChiSquareBounds.m)                                                                                                                                   |

## Notes not in the equations

- Sections `sec:pf-default-scenario-earlier` (default scenario and the earlier
  matched comparison, kept at Git tag `pre-reorganization`) and
  `sec:pf-checks-limits-implementation` (checks and limits) are prose only.
- The primitive measurement functions are derived in
  [`ekf_equations.tex`](../derivations/ekf_equations.tex) (`sec:sensors`), and
  the general iterated EKF in [`iekf_notes.tex`](../derivations/iekf_notes.tex).
