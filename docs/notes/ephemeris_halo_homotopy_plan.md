# Ephemeris Halo Homotopy: Implementation Plan (v2)

Replaces the Artifact "Ephemeris Halo Homotopy: Implementation Plan" (Nov 24,
2026, checked against coa e83f8cb / emframe 6207edb). This plan is updated for
the analytic state Jacobian in emframe v0.4.0.

**Audience:** an implementing agent. Read `CLAUDE.md` in both repositories
first. Their conventions bind every step: help format, `arguments` blocks, extra
outputs only `if nargout > 1`, `snake_case` parameters, the copyright line, and
MISS_HIT clean at 88 columns. Also: `eq:` labels in LaTeX with `% IMPL:` lines,
tests citing labels, and atomic commits after the user approves. **The LaTeX is
the math authority.** Step 1 writes the derivation, and the code follows it.

## Status (2026-12-09)

- Steps 1–9 and 13 are done; Step 10 ran at the perigee epoch.
- The user closed Steps 10 and 12 with the eight-revolution baseline in
  `data/ephemeris_halo/` (two padding revolutions on each side). Start epochs
  are subsampled from it instead of being continued one by one. Its long-arc
  frame check does not close, which is expected for an unstable orbit at
  MATLAB's attainable tolerances, not a defect.
- Step 14 is done (`docs/guides/ephemeris_halo_homotopy.md`).
- Step 11 (granule-edge measurement) and Step 13b remain open.
- D7, feeding the result into the tether filter, is the next change.

______________________________________________________________________

## 0. Decisions (approved 2026-12-07)

The user approved the recommended option for every decision, D1–D7. The
alternatives column is kept for reference. D3 was superseded by the user's
approval of the v0.4.0 analytic Jacobian and the epoch flow identity.

| #   | Question                                                                          | Recommended                                                                                                                             | Alternative                                    | Effect of the alternative                                                                                                                                        |
| --- | --------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| D1  | Homotopy-parameter symbol. `pulsating_filter.tex` already uses λ for Kepler time. | ε (code: `epsilon`)                                                                                                                     | Rename the Kepler time                         | Edits to the published filter section                                                                                                                            |
| D2  | CR3BP end f_C                                                                     | **Kepler-rate pulsating CR3BP**, the filter's own model (`coa.orbit.pulsatingCr3bp` with `coa.frame.scales`)                            | The autonomous CR3BP in τ (old plan)           | Old plan §1–2. f_C becomes autonomous and the reference halo is sampled, not propagated. The path then has to absorb the ±11% frame-rate swing (old §12 risk 1). |
| D3  | Source of the ephemeris Jacobian A_P and the epoch partial                        | **Superseded:** use the analytic state Jacobian from emframe v0.4.0 and the flow identity for the start-epoch partial.                  | None for the current implementation            | No explicit time partial or shifted-epoch propagation is needed.                                                                                                 |
| D4  | Hessian                                                                           | Gauss–Newton only (H = W)                                                                                                               | Staged GN → BFGS → L-BFGS (old §5.4)           | Only if GN visibly stalls                                                                                                                                        |
| D5  | Path stalls                                                                       | No fidelity-staging code. If a path stalls, stop and report.                                                                            | Staged f_P with a second parameter (old §6.8)  | Added only after a real stall                                                                                                                                    |
| D6  | Granule breakpoints (integrator restarts at DE440 granule edges)                  | Not up front. Step 11 measures whether ode113 at 1e-12 loses accuracy across granule edges.                                             | Expose `prepared.breakpoints` from emframe now | Small emframe API addition (Step 13b)                                                                                                                            |
| D7  | Feeding the result into the tether filter demo                                    | Out of scope here. The experiment saves the rotating solver-unit state at the start epoch in the form `ScenarioConfig.halo_state` uses. | Wire it into `tetherFilterDemo` now            | A separate change after the sweep                                                                                                                                |
| D8  | Pseudo-arclength step control                                                     | Fixed step for Step 8; add the adaptive method B rule and safeguards in §8 at Step 8b                                                   | Retain fixed step throughout                   | Adaptive control is introduced and reviewed at its own gate; fixed mode remains available                                                                        |

Why D2 is recommended: with f_C = n̄²·a_CR3BP(ρ, v/n̄) + (n̄_τ/n̄)·v, the
λ-start reference is still an exact f_C trajectory, since the CR3BP halo is
periodic in Kepler time. It already follows the ephemeris Earth–Moon distance
and its rate. The homotopy then carries only what the filter model misses: ω ≠ n
e_z, out-of-plane frame motion, the Sun and planets, and 1PN. That is a shorter
path than the old plan's, and it reuses code the filter already tests. The cost
is that f_C now depends on τ, so the epoch partial is nonzero at ε = 0. D3
handles that.

The tether filter has since moved to `coa.orbit.pulsatingEarthMoon`; f_C stays
`coa.orbit.pulsatingCr3bp`, where the CR3BP halo is an exact trajectory.

Under D3, emframe evaluates A_P analytically at fixed epoch, including the solar
1PN terms. The segment integrates the STM and epsilon sensitivity and computes
the start-epoch partial as f_f − Φ f_0. These formulas are analytic; their
numerical values still depend on integration accuracy. Fixed interior granule
boundaries do not change the identity; endpoint discontinuities need one-sided
interpretation and the Step 11 numerical study remains open.

______________________________________________________________________

## 1. What changed since the old plan

| Old plan says                                                                                                      | Now                                                                                                                                                                                                                                                     |
| ------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `ephem_integrator` functions `pulsatingRotatingDerivative`, `+interp/prepareScalarDe440`, `prepareDe440BodyStates` | Namespace `emframe`: `emframe.dynamics.pulsatingRotating`, `emframe.de440.prepareScalar`, `emframe.de440.prepareBodyStates`, `emframe.de440.prepareDynamicsEphemeris`                                                                                   |
| Plumbing missing: coa → emframe dependency, DE440 paths                                                            | Done. The submodule is at `external/ephem_integrator`, and `buildfile` adds it to the path. DE440 is read through `emframe.de440.readConfigured(config_path)` with a JSON config (see `experiments/tether_filter/ephemeris-truth-config.example.json`). |
| "Freeze and pin the submodule" step                                                                                | Normal submodule pin; emframe v0.4.0 supplies the analytic state Jacobian                                                                                                                                                                               |
| Moon at nd = 3 is the evaluator's cap                                                                              | Still true; the state Jacobian and epoch identity need no higher time derivatives                                                                                                                                                                       |
| `examples/ephemerisHaloHomotopy.m`                                                                                 | coa has no `examples/`. Experiments live in `experiments/<topic>/`, with support packages `+<topic>Support/`, and outputs go to the git-ignored `runs/`.                                                                                                |
| τ₁ = 0 at the start epoch                                                                                          | `prepareScaledDynamics` puts τ = 0 at `window(1)`. With a margin before ET₀, τ₁ = (ET₀ − window(1))/T\*.                                                                                                                                                |
| f_C autonomous in τ                                                                                                | D2: the Kepler-rate model the filter already uses                                                                                                                                                                                                       |
| 54 equations per segment (state, STM, λ, epoch)                                                                    | 48 (state, STM, ε). The epoch partial follows from the flow identity.                                                                                                                                                                                   |
| Synthetic circular ephemeris helper in emframe                                                                     | coa test fixture built from function handles. emframe's `prepared` struct is just handles, so emframe needs no change.                                                                                                                                  |
| Symbols λ, ν, T_i, W, F, t, G                                                                                      | Clash with `nomenclature.tex` (Kepler time λ, innovation ν, tension T, diffusion W\_\*, filter Jacobian F, time t). New symbols are in §2.                                                                                                              |
| BFGS/L-BFGS, fidelity staging, epoch-jump formula, fourth-order evaluator                                          | Deferred (D3–D6)                                                                                                                                                                                                                                        |

Still valid, and carried forward: the KKT formulation (cost, constraints,
Gauss–Newton), pseudo-arclength (tangent, bordered corrector, landing at ε = 1),
the eight-epoch apsis sweep, the validation checks, the risks, and the sources
[1]–[5]. Steps 7–8 use a small fixed continuation step; Step 8b introduces the
adaptive replacement in §8 (decision D8, approved 2026-12-07).

______________________________________________________________________

## 2. Symbols (add to `nomenclature.tex`, new subsection)

| Symbol         | Code name                                                           | Meaning                                                                 |
| -------------- | ------------------------------------------------------------------- | ----------------------------------------------------------------------- |
| ε              | `epsilon`                                                           | Homotopy parameter, 0 (CR3BP) → 1 (ephemeris)                           |
| f_C, f_P       | —                                                                   | Kepler-rate CR3BP and ephemeris pulsating RHSs, state [ρ; v], v = dρ/dτ |
| x_i, τ_i, Δτ_i | `patches.states(:, i)`, `patches.epochs(i)`, `patches.durations(i)` | Patch state, epoch (solver time), segment duration                      |
| X              | `variables`                                                         | [x_1; …; x_n; Δτ_1; …; Δτ\_{n−1}; τ_2; …; τ_n]                          |
| c(X; ε), Dc    | `constraints`, `constraint_jacobian`                                | Continuity: 6(n−1) state rows and (n−1) epoch rows                      |
| 𝒲              | `weights` (sparse diagonal)                                         | Cost weights: I₆ per state, 0 per Δτ_i, w_τ per τ_i                     |
| γ              | `multipliers`                                                       | KKT multipliers                                                         |
| Z              | `unknowns`                                                          | [X; γ]                                                                  |
| 𝒢(Z; ε)        | `residual`                                                          | KKT residual [𝒲(X − X_ref) + Dcᵀγ; c]                                   |
| Δs, ψ, ϑ       | `step`, `tangent`, `turn_angle`                                     | Arclength step, unit tangent, angle between tangents                    |
| P_K, N, m      | `period`, `revolutions`, `per_revolution`                           | Halo period in Kepler time, padded revolutions, patches per revolution  |

______________________________________________________________________

## 3. Mathematics to write first (`docs/derivations/ephemeris_halo_homotopy.tex`)

Add `\input{ephemeris_halo_homotopy}` to `main.tex` after `pulsating_filter`.
Use `\section{Ephemeris halo homotopy}\label{sec:ephemeris-halo-homotopy}` and
the label prefix `eq:hh-`. Reuse `eq:pf-*` by `\eqref` and do not restate them.
Every label below gets `% IMPL:` lines naming the function that implements it.

| Label                       | Content                                                                                                                                                                                                      |
| --------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `eq:hh-dynamics`            | f = (1−ε)f_C(τ, x) + εf_P(τ, x). Both have kinematic rows v. f_C is `eq:pf-pulsating-cr3bp` with n̄(τ) and n̄_τ(τ) from `eq:pf-kepler-rate`/`eq:pf-scaled-frame`; f_P is `emframe.dynamics.pulsatingRotating`. |
| `eq:hh-jacobian`            | A(τ, x; ε) = (1−ε)A_C + εA_P. A_C comes from `eq:pf-pulsating-cr3bp`.                                                                                                                                        |
| `eq:hh-ephemeris-jacobian`  | A_P is the analytic state Jacobian returned by emframe, including 1PN terms.                                                                                                                                 |
| `eq:hh-variational`         | Φ' = AΦ, Φ(0) = I; w_ε' = A w_ε + (f_P − f_C), w_ε(0) = 0.                                                                                                                                                   |
| `eq:hh-segment-partials`    | ∂x_f/∂x_i = Φ; ∂x_f/∂Δτ_i = f_f; ∂x_f/∂ε = w_ε; ∂x_f/∂τ_i = f_f − Φ f_i (fixed initial state and duration).                                                                                                  |
| `eq:hh-variables`           | X; τ₁ fixed                                                                                                                                                                                                  |
| `eq:hh-cost`                | J = ½(X − X_ref)ᵀ𝒲(X − X_ref)                                                                                                                                                                                |
| `eq:hh-constraints`         | c_i = [x_f,i − x\_{i+1}; τ_i + Δτ_i − τ\_{i+1}]                                                                                                                                                              |
| `eq:hh-constraint-jacobian` | Banded Dc (old §5.2, with the τ₁ column removed)                                                                                                                                                             |
| `eq:hh-kkt`                 | 𝒢(Z; ε) = 0; 𝒢_Z = [𝒲 Dcᵀ; Dc 0] (Gauss–Newton); 𝒢_ε = [0; ∂c/∂ε]                                                                                                                                            |
| `eq:hh-newton`              | Fixed-ε Newton: 𝒢_Z δZ = −𝒢                                                                                                                                                                                  |
| `eq:hh-tangent`             | Bordered tangent: [𝒢_Z 𝒢_ε; ψ\_{k,Z}ᵀS ψ\_{k,ε}] ψ = [0; 1], then normalize in the S-metric on (X, ε)                                                                                                        |
| `eq:hh-arclength`           | N = (Z − Z_k)ᵀSψ\_{k,Z} + (ε − ε_k)ψ\_{k,ε} − Δs = 0, with the bordered Newton step                                                                                                                          |
| `eq:hh-step-control`        | Adaptive step rule, rejection and safeguards in §8                                                                                                                                                           |
| `eq:hh-reference`           | The reference: propagate f_C from [ρ₀; n̄(τ₁)u₀], where (ρ₀, u₀) is the corrected CR3BP halo state. Stop when the Kepler time ∫n̄ dτ reaches N·P_K, and sample n points evenly in τ.                           |
| `eq:hh-apsides`             | Perigee and apogee as zeros of RᵀV, with the eight-epoch spacing (old §7.1)                                                                                                                                  |
| `eq:hh-halo-correction`     | Symmetric single shooting in the CR3BP: unknowns (z₀, ẏ₀, P_K/2) with x₀ fixed; targets y = ẋ = ż = 0 at P_K/2                                                                                               |

______________________________________________________________________

## 4. Code layout

**emframe:** v0.4.0 supplies the state Jacobian; D6's breakpoint API remains
deferred.

**coa: new package `toolbox/+coa/+shooting/`**, with tests in
`tests/unit/shooting/`. Two functions go in existing packages, plus one new
experiment folder.

```text
toolbox/+coa/+orbit/correctHalo.m                  (new)
toolbox/+coa/+frame/lunarApsides.m                 (new)
toolbox/+coa/+shooting/homotopyRhs.m
toolbox/+coa/+shooting/propagateSegment.m
toolbox/+coa/+shooting/discretizeReference.m
toolbox/+coa/+shooting/packVariables.m
toolbox/+coa/+shooting/unpackVariables.m
toolbox/+coa/+shooting/continuityConstraints.m
toolbox/+coa/+shooting/kktResidual.m
toolbox/+coa/+shooting/newtonCorrect.m             (generic in the residual)
toolbox/+coa/+shooting/pseudoArclength.m           (generic in the residual)
toolbox/+coa/+shooting/continueHomotopy.m          (wires the pieces for one epoch)
tests/support/+testInputs/circularEphemerisInputs.m (new fixture)
experiments/ephemeris_halo/ephemerisHaloHomotopy.m
experiments/ephemeris_halo/+ephemerisHaloSupport/homotopyOptions.m
experiments/ephemeris_halo/+ephemerisHaloSupport/prepareEpochParameters.m
experiments/ephemeris_halo/+ephemerisHaloSupport/validateResult.m
experiments/ephemeris_halo/+ephemerisHaloSupport/+plots/plotHomotopy.m
docs/derivations/ephemeris_halo_homotopy.tex
docs/guides/ephemeris_halo_homotopy.md             (usage + label → code map)
```

Design rule: `newtonCorrect` and `pseudoArclength` take a handle
`residual_fn(unknowns, epsilon)` that returns
`[residual, d_unknowns, d_epsilon]`. They know nothing about orbits, so they can
be tested on a scalar toy. `kktResidual` is the only function that knows the KKT
structure.

______________________________________________________________________

## 5. Function-by-function specification

Sizes are for n patches; units are solver units (lengths / L\*, times / T\*)
unless stated. Each function's help ends with
`Implements eq:hh-... (docs/derivations/ephemeris_halo_homotopy.tex)`.

### 5.1 `coa.orbit.correctHalo`

```text
[state_0, period, info] = coa.orbit.correctHalo(guess, period_guess, mu, Name=Value)
```

- `guess` 6×1 CR3BP state at the x–z plane crossing (y = ẋ = ż = 0).
  `period_guess` is the nondimensional period and `mu` the mass fraction.
  Options: `tolerance` = 1e-12, `max_iterations` = 20.
- Unknowns: z₀, ẏ₀, half-period. Fix x₀. Propagate state + STM (42 equations) in
  a **local** RHS built on `coa.orbit.cr3bp` (it already returns `da_dp`,
  `da_dv`), using `ode113` with RelTol = AbsTol = 1e-13. Fixed-duration
  propagation to the half period; no events.
- Newton on the 3×3 system [y; ẋ; ż](P/2) = 0. The columns come from the STM
  rows (2, 4, 6), columns (3, 5), plus f at P/2 for the half-period column.
- `info`: iterations, final residual. Error
  `coa:orbit:correctHalo:NotConverged`.
- Implements `eq:hh-halo-correction`.
- **Test** `tests/unit/orbit/CorrectHaloTest.m`: seed
  `ScenarioConfig().halo_state` (JPL μ = 0.012150585609624) with period
  2.78261469. Check that it converges, that the full-period return error is \<
  1e-10, and that the period is within 1e-6 of the seed. A run at the DE440 μ
  also converges.

### 5.2 Analytic ephemeris state Jacobian

```text
[derivative, jacobian] = emframe.dynamics.pulsatingRotating(time, state, parameters)
```

- The second output is the analytic 6-by-6 state Jacobian at fixed `time`, in
  the call's units; it is computed only when requested.
- `coa.shooting.homotopyRhs` implements `eq:hh-ephemeris-jacobian`.
- **Test** in `tests/unit/orbit/EphemerisPulsatingAccelerationTest.m`, extended:
  - On `testInputs.circularEphemerisInputs`, it equals the
    `coa.orbit.pulsatingCr3bp` acceleration Jacobian to 1e-12. Independent
    state-derivative checks are also provided by emframe.

### 5.3 `coa.frame.lunarApsides`

```text
[perigee_times, apogee_times] = coa.frame.lunarApsides(parameters, time_window)
```

- Scans RᵀV (from `parameters.ephemeris.moon(t)`) on a grid of 0.5-day spacing
  over `time_window` (solver τ), and refines each sign change with `fzero`. A
  minus-to-plus crossing is perigee and plus-to-minus is apogee.
- Implements `eq:hh-apsides`.
- **Test** `tests/unit/frame/LunarApsidesTest.m`: an analytic eccentric Kepler
  ephemeris in a handle fixture, built inline in the test, gives the known apsis
  times to 1e-8.

### 5.4 `coa.shooting.homotopyRhs`

```text
[derivative, jacobian, d_depsilon] = coa.shooting.homotopyRhs(time, state, epsilon, parameters)
```

- `frame = coa.frame.scales(time, parameters)` supplies n̄, n̄_τ and μ, exactly
  as in `coa.sim.internal.estimate.filterRate`. f_C = \[v; pulsatingCr3bp(state,
  mu, frame.rate, frame.rate_dot)\], and f_P =
  `emframe.dynamics.pulsatingRotating(time, state, parameters)`.
- `jacobian` (6×6) is computed when `nargout > 1`; `d_depsilon` = f_P − f_C is
  returned when `nargout > 2`.
- Requires 0 ≤ ε ≤ 1, except that `pseudoArclength` may evaluate slightly past
  1\. Validate `epsilon` as real and finite only.
- Implements `eq:hh-dynamics`, `eq:hh-jacobian`.
- **Test** `tests/unit/shooting/HomotopyRhsTest.m`:
  - ε = 0 equals `filterRate`'s free-body model and ε = 1 equals
    `pulsatingRotating`.
  - `d_depsilon` = f_P − f_C, and the Jacobian matches central differences.
  - On the circular fixture f_C = f_P.

### 5.5 `coa.shooting.propagateSegment`

```text
segment = coa.shooting.propagateSegment(start_time, duration, state_0, epsilon, parameters, Name=Value)
```

- Integrates 48 equations (state, Φ(:), w_ε) with `ode113` (name-value `ode`,
  default RelTol = AbsTol = 1e-12) from `start_time` to `start_time + duration`.
- The epoch partial is `f(end) - stm * f(start)` with initial state and duration
  fixed. The `epoch_step` option has been removed.
- Returns the struct fields `final_state`, `stm`, `d_depsilon`, `d_dduration` (f
  at the end) and `d_dstart`.
- Implements `eq:hh-variational`, `eq:hh-segment-partials`.
- **Test** `tests/unit/shooting/PropagateSegmentTest.m` on
  `testInputs.syntheticEphemerisInputs`, ε = 0.5:
  - Every partial matches finite differences of `final_state`.
  - On the circular fixture at ε = 0, `d_dstart` ≈ 0 (f_C is autonomous when ℓ
    is constant).

### 5.6 `coa.shooting.discretizeReference`

```text
patches = coa.shooting.discretizeReference(halo_state, period, revolutions, per_revolution, start_time, parameters)
```

- Converts CR3BP velocity to pulsating velocity: v = n̄(start_time)·u
  (`coa.frame.scales`).
- Propagates [state; Kepler time] at ε = 0 with dK/dτ = n̄(τ), and stops on the
  `ode113` event K = revolutions·period.
- Samples n = revolutions·per_revolution + 1 points evenly in τ with `deval`.
  Returns `states` 6×n, `epochs` 1×n, `durations` 1×(n−1), `kepler_times` 1×n,
  `start_time`.
- Implements `eq:hh-reference`.
- **Test** `tests/unit/shooting/DiscretizeReferenceTest.m`:
  - Patch count and epoch ordering are right.
  - Continuity of consecutive patches at ε = 0 holds to 1e-10.
  - On the circular fixture the states equal the CR3BP halo sampled at the
    Kepler times.

### 5.7 `coa.shooting.packVariables` / `unpackVariables`

```text
variables = coa.shooting.packVariables(patches)
patches = coa.shooting.unpackVariables(variables, template)
```

- The layout of `eq:hh-variables`. `template` is a patches struct that supplies
  n and `start_time` (τ₁).
- **Test** `tests/unit/shooting/PackVariablesTest.m`: a round trip, and the
  length 8n − 2.

### 5.8 `coa.shooting.continuityConstraints`

```text
[constraints, constraint_jacobian, d_depsilon] = coa.shooting.continuityConstraints(variables, epsilon, problem)
```

- Calls `propagateSegment` for each segment. Use a `for` loop; a `parfor` swap
  is a one-word change later.
- Assembles `constraints` 7(n−1)×1 and a sparse `constraint_jacobian`
  7(n−1)×(8n−2), banded as in `eq:hh-constraint-jacobian`. There is no τ₁
  column. `d_depsilon` is 7(n−1)×1 and is zero on the epoch rows.
- Implements `eq:hh-constraints`, `eq:hh-constraint-jacobian`.
- **Test** `tests/unit/shooting/ContinuityConstraintsTest.m`:
  - At the reference with ε = 0 the constraints are ≤ 1e-10.
  - The Jacobian and `d_depsilon` match finite differences with 4 patches on
    `testInputs.syntheticEphemerisInputs`.

### 5.9 `coa.shooting.kktResidual`

```text
[residual, d_unknowns, d_epsilon, info] = coa.shooting.kktResidual(unknowns, epsilon, problem)
```

- `problem` fields: `template`, `reference` (X_ref), `weights` (sparse diagonal
  𝒲), `parameters`, `options`.
- Computes residual = [𝒲(X−X_ref) + Dcᵀγ; c], `d_unknowns` = [𝒲 Dcᵀ; Dc 0]
  (sparse, Gauss–Newton), and `d_epsilon` = [0; ∂c/∂ε] (Gauss–Newton;
  deliberately omits `(∂Dc/∂ε)ᵀγ`).
- `info` holds the cost J, ‖c‖∞ and the stationarity norm.
- Implements `eq:hh-kkt`.
- **Test** `tests/unit/shooting/KktResidualTest.m`:
  - The residual is ≈ 0 at (X_ref, γ = 0, ε = 0).
  - Block structure and sizes are right.
  - On an ε-dependent linear constraint with nonzero γ, verify the returned
    `d_epsilon` is the declared Gauss–Newton approximation `[0; ∂c/∂ε]`, while
    finite differences of the exact residual expose the omitted upper block
    `(∂Dc/∂ε)ᵀγ`.
  - The weighted-projection identity holds on a random linear toy, with c
    replaced by a handle. To allow that, `problem.constraint_fn` is an optional
    override that defaults to `continuityConstraints`; tests use it. Keep it
    only if needed.

### 5.10 `coa.shooting.newtonCorrect`

```text
[unknowns, info] = coa.shooting.newtonCorrect(residual_fn, unknowns, epsilon, Name=Value)
```

- Each step solves δ = −d_unknowns \\ residual. MATLAB's sparse `\` on a
  symmetric indefinite matrix uses LDLᵀ.
- If ‖residual‖ grows, halve the step, at most 10 times.
- Stops when ‖residual‖∞ < `residual_tolerance` (1e-11) and ‖δ‖∞ \<
  `step_tolerance` (1e-10). At most `max_iterations` (10).
- `info`: iterations, residual history, converged flag. This is the fixed-ε
  corrector of old §5, used at the start and at the finish.
- Implements `eq:hh-newton`.
- **Test** `tests/unit/shooting/NewtonCorrectTest.m`: a 2-D nonlinear toy with a
  known root converges quadratically. A non-convergent toy returns
  `converged = false` and does not error.

### 5.11 `coa.shooting.pseudoArclength`

```text
[path, log, info] = coa.shooting.pseudoArclength(residual_fn, unknowns, epsilon, Name=Value)
```

- `options` fields: `metric_mask` (logical, which unknowns count in the
  arclength: X, not γ), `initial_step` 0.02 (fixed nominal step),
  `max_corrector_iterations` 6, `target` 1, `max_steps` 1000,
  `residual_tolerance` 1e-11, `step_tolerance` 1e-10, and optional `progress_fn`
  for per-attempt status. The mask defaults to all unknowns and must be
  specified to exclude multipliers.
- Algorithm (old §6, with the renamed symbols):
  - Initial tangent: solve 𝒢_Z b = −𝒢_ε, set ψ ∝ (b, 1) and normalize in the
    masked metric.
  - Then repeat: predict, run the bordered Newton (sparse LU via `\`), and take
    the new tangent by the bordered solve reusing the matrix. Use the fixed
    nominal step for now; if a corrector fails, stop and report rather than
    adapt the step.
  - Landing: when the predictor crosses `target` in either direction, shorten Δs
    to land on it. If the corrected point crosses the target but the predictor
    did not, shorten Δs using the corrected crossing and repeat the bordered
    correction. Then call `newtonCorrect` at ε = `target`.
- Returns a struct array of accepted points (unknowns, ε, ψ, Δs, iterations, ϑ),
  a `log` table of every attempt including target-crossing refinements and
  failures, and `info` with the convergence status and reason. If `info` is not
  requested, failure also raises a warning.
- Implements `eq:hh-tangent`, `eq:hh-arclength`.
- **Step 8b:** add `step_control`, the adaptive options, per-attempt diagnostics
  and retry behavior in §8.4–8.5; keep `"fixed"` mode and the progress callback.
  Adaptive mode becomes the default only in that step, after the Step 8
  fixed-step gate.
- **Test** `tests/unit/shooting/PseudoArclengthTest.m` (since split into
  `PseudoArclengthPathTest.m` and `PseudoArclengthStepControlTest.m`):
  - The scalar fold toy 𝒢(z, ε) = ε − 4z(1−z), started at (0, 0) with target −1,
    is traversed. With the specified positive-ε initial tangent, the path passes
    the fold at z = ½, continues when ψ_ε changes sign, and lands on ε = −1.
  - A linear toy lands exactly on the target.
  - The fold toy cannot both traverse the fold and land on ε = 1: ε = 1 is its
    maximum, where the fixed-ε Jacobian is singular.
  - At Step 8b, retain the fixed-mode tests and add the adaptive, rejection,
    zero-correction and logging tests in §8.6.

### 5.12 `coa.shooting.continueHomotopy`

```text
result = coa.shooting.continueHomotopy(patches, parameters, Name=Value)
```

- Builds `problem` and Z₀ = [packVariables(patches); zeros(7(n−1), 1)].
- Start check: `newtonCorrect` at ε = 0 must converge in ≤ 1 iteration.
  Otherwise error `coa:shooting:continueHomotopy:BadReference`.
- Runs `pseudoArclength` to ε = 1, then unpacks the final patches.
- `result` fields: `patches`, `multipliers`, `path`, `log`, `converged`,
  `reason`, `start_correction`, `options`. `options` holds the weights (w_τ =
  1e-3, now fixed in `coa.shooting.leastChangeWeights` and no longer an option),
  tolerances, the pseudo-arclength options and the segment options. Options are
  `arguments`-block name-value pairs; `continuation` and `segment` are structs
  of the pseudoArclength and propagateSegment name-value options, and
  `continuityConstraints` reads the segment struct from `problem.options`.
- **Test** `tests/unit/shooting/ContinueHomotopyTest.m`:
  - On the circular fixture (f_P = f_C), the patches stay at the reference for
    every ε (max deviation ≤ 1e-9) and ε = 1 is reached in ≤ 10 steps using a
    fixed fixture-only step of 0.2. Use 1 revolution with 4 patches; the
    production default remains 0.02.
  - At Step 8b, keep the fixed-step test explicit and add an adaptive-mode check
    of the same invariance and target landing, including its step count and
    total residual evaluations.

### 5.13 `tests/support/+testInputs/circularEphemerisInputs.m`

```text
[parameters, mu] = testInputs.circularEphemerisInputs()
```

- An **unscaled, nondimensional** `parameters` struct, so that
  `validateDynamicsScales` passes with no `scales` field:
  - `force = emframe.makeForceModel(constants, [399, 301], false)`, where
    `constants` holds all eleven IDs, the Earth GM 1−μ, the Moon GM μ, and
    placeholders for the others.
  - `ephemeris` holds handles: `moon(t)` = 3×4 [R V A J] of a unit circle at
    unit rate; `emb(t)` = zeros(3, 3); `body_state(id, t)` returns the Earth at
    −μR and the Moon at (1−μ)R; `earth_acceleration` likewise.
- In this fixture f_P = f_C exactly. It is the ground truth for 5.2, 5.4, 5.5,
  5.6 and 5.12.

### 5.14 Experiment `experiments/ephemeris_halo/`

- Step 10 clarification: the perigee is the first retained patch; fix its epoch
  throughout continuation, with one revolution of padding on either side of the
  retained two. Report ballistic deviations, and use a coarse `1e-7` solver-unit
  threshold for independent continuity and frame checks. The eight-epoch spacing
  is deferred to Step 12.
- Runtime experiment: the user authorized fewer patches and looser continuation
  tolerances to reach epsilon one faster. A successful perigee trial used one
  segment per revolution, integration tolerances `3e-7`, KKT residual tolerance
  `3e-5`, and step tolerance `3e-4`. Independent validation retains the `1e-7`
  acceptance threshold, using tighter `3e-14` integration tolerances after a
  tolerance study exposed amplified frame-check integration errors. An initial
  step of `1.1` and contraction limit `1.5` yielded a single accepted landing
  step. This aggressive setting checks cost only at accepted points, not between
  them. The demonstrated segment defect is close to the validation threshold,
  and the looser KKT tolerance weakens the stationarity check; the independently
  validated configuration is demonstrated for one epoch, not certified for the
  later sweep.
- The user additionally limits the weighted least-change cost to `1e-3`; every
  accepted continuation point is checked, and any excess fails the run's
  validation even if epsilon one and the continuity checks succeed.
- The folder already holds the halo correction, apsides, segment,
  reference-continuity, circular-continuation and scalar-fold demos, and
  `+ephemerisHaloSupport/propagate.m`, which integrates
  `coa.shooting.homotopyRhs` with `ode113` and errors on early stops.
- `+ephemerisHaloSupport/homotopyOptions.m`: modeled on
  `tetherFilterSupport.demoOptions`, it returns a struct with:
  - `config_path` (reuse the shared `config/ephemeris-truth-config.json`, from
    `coa.sim.ephemerisConfigPath`), `search_start_et`, `length_scale` and
    `time_scale` (the filter's values), the halo seed and period, `revolutions`
    4, `per_revolution` 1, `retained_revolutions` 2, `epoch_margin_days` 5;
  - the continuation and ODE options, `plot_modes` and `output_folder`
    (`runs/ephemeris_halo/<timestamp>`).
- `prepareEpochParameters(data, start_et, span_s, options)`: window = \[start_et
  − margin, start_et + span_s + margin\]. Calls
  `emframe.prepareScaledDynamics(data, window, emframe.makeForceModel(emframe.de440.constants(data)), scales)`,
  the same force model as `coa.sim.prepareEphemeris`, and returns parameters and
  τ₁.
- `validateResult(result, parameters, options)` (old §8):
  - Independent re-propagation of every segment at ε = 1 with plain `ode113` on
    `pulsatingRotating`.
  - Ballistic re-propagation from the first retained patch over the retained
    span: max deviation in km and m/s.
  - A frame cross-check through `emframe.orbit.pulsatingToEmbInertial` +
    `emframe.dynamics.embInertial`.
  - Returns a summary row.
- `plotHomotopy(results, options)`: path plots (J, max deviation and Δs against
  ε) and the geometry against the CR3BP halo, following `plot_modes`.
- `ephemerisHaloHomotopy.m` script:
  1. Load DE440, correct the halo at the DE440 μ, and find the apsides (§5.3)
     over one anomalistic month after `search_start_et`.
  2. Form the eight epochs.
  3. For each epoch: prepare the parameters, discretize, continue, validate, and
     save a MAT file. The MAT file holds patches (τ, ET, pulsating and EMB-J2000
     km/km·s⁻¹ states), the dense trajectory, the log, the reproducibility
     metadata (`git rev-parse HEAD` of both repos, DE440 file names, μ, L\*,
     T\*, N, m, weights, tolerances), and the rotating solver-unit state at the
     first retained epoch from `emframe.orbit.pulsatingToRotating` (D7).
  4. Write the summary table.
- **Test**: `tests/unit/experiments/EphemerisHaloSupportTest.m`.
  `validateResult` on the circular fixture returns a zero deviation, and
  `homotopyOptions` returns every field.

______________________________________________________________________

## 6. Implementation order

One commit per step, each with its tests; stop at each gate.

| Step | Work                                                                                                                                                                                                                                                                                      | Gate                                                                                                                                                                          |
| ---- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1    | LaTeX section, nomenclature subsection, `main.tex` input                                                                                                                                                                                                                                  | `latexmk -pdf main.tex` builds; user reviews the math                                                                                                                         |
| 2    | `testInputs.circularEphemerisInputs` + analytic emframe Jacobian                                                                                                                                                                                                                          | 5.2 tests pass                                                                                                                                                                |
| 3    | `correctHalo`                                                                                                                                                                                                                                                                             | 5.1 tests pass                                                                                                                                                                |
| 4    | `homotopyRhs` + `propagateSegment`                                                                                                                                                                                                                                                        | 5.4, 5.5 tests pass. **Benchmark one 1.4-day segment on real DE440 at ε = 1 and report seconds.** If it takes more than about 30 s, stop and ask (go to Step 13 or `parfor`). |
| 5    | `discretizeReference`, pack/unpack, `continuityConstraints`                                                                                                                                                                                                                               | 5.6–5.8 tests pass                                                                                                                                                            |
| 6    | `kktResidual`, `newtonCorrect`                                                                                                                                                                                                                                                            | 5.9, 5.10 tests pass                                                                                                                                                          |
| 7    | `pseudoArclength`                                                                                                                                                                                                                                                                         | The fold toy is traversed                                                                                                                                                     |
| 8    | `continueHomotopy`                                                                                                                                                                                                                                                                        | The circular path stays at the reference                                                                                                                                      |
| 8b   | Adaptive step control, derivation and continuation options (§8)                                                                                                                                                                                                                           | §8.6 tests pass; compare accepted steps and total residual evaluations against fixed mode on the circular and fold fixtures; review the plots and logs                        |
| 9    | `lunarApsides`                                                                                                                                                                                                                                                                            | 5.3 test passes                                                                                                                                                               |
| 10   | Experiment support + script; first real run at the perigee epoch only                                                                                                                                                                                                                     | ε = 1 reached; §5.14 validation passes; user reviews the plots                                                                                                                |
| 11   | Granule-jump measurement (decides D6): along the converged arc, compare the segment end states from (a) plain `ode113` and (b) `ode113` restarted at each granule edge, where the edges are computed locally in the experiment from `data.record_start_jd` and the pointer granule counts | If the difference is < 1e-11, D6 stays "no". Otherwise go to Step 13b.                                                                                                        |
| 12   | **Superseded:** start epochs are subsampled from the eight-revolution baseline in `data/ephemeris_halo/`                                                                                                                                                                                  | —                                                                                                                                                                             |
| 13   | **Done:** emframe v0.4.0 analytic state Jacobian and the epoch flow identity. Step 13b (`prepared.breakpoints`) remains deferred.                                                                                                                                                         | The analytic Jacobian and epoch identity pass independent checks                                                                                                              |
| 14   | **Done.** Docs: `docs/guides/ephemeris_halo_homotopy.md` (usage + label → code map), `toolbox.md` section for `coa.shooting`, README feature list, the CLAUDE.md layout table (`coa.shooting`, `experiments/ephemeris_halo/`), CHANGELOG `[Unreleased]`                                   | `grep -r "eq:hh-"` finds the equation, the implementation and the tests for every label                                                                                       |

Runs are slow (see memory: demos are slow). Unit tests use the circular and
synthetic fixtures only, and real DE440 runs happen only at Steps 4, 10, 11 and
12\.

______________________________________________________________________

## 7. Risks

- **Cost.** The analytic A_P avoids repeated perturbed RHS evaluations, and the
  epoch identity avoids two extra segment propagations. Measure total runtime
  and correction counts rather than assuming a full-run speedup.
- **Sensitivity accuracy.** The Jacobian formula is analytic, but the STM and
  epsilon sensitivity are integrated numerically; assess tolerance and
  granule-edge effects, especially on unstable long segments.
- **Folds in ε.** Pseudo-arclength handles them.
- **Path stall.** Stop and report (D5).
- **Adaptive-control assumptions.** The §8 iteration model and contraction
  safeguard are heuristics for this Gauss–Newton corrector. Compare actual
  residual evaluations, accepted and rejected steps, and convergence in fixed
  and adaptive modes; do not assume fewer Newton updates imply lower cost.
- **Window.** It must cover the padded span plus epoch drift; the margin
  defaults to 5 days. Prepared queries error outside the window, by design.
- **Singular 𝒢_Z at ε = 0.** It is singular if 𝒲 is not positive definite on
  null(Dc). The 5.12 circular test and the start check catch this; the fix is a
  small weight on Δτ_i.

## 8. Adaptive step size (decision D8, approved 2026-12-07)

Source: Allgower & Georg [5], ch. 6 (book pp. 44–60) and §9.2 (pp. 92–93). The
equation numbers below are the book's. Step 8b implements the adaptive rule
below; fixed control remains available explicitly. The user approved §8.4
(method B plus two safeguards from method A) as D8.

### 8.1 Quantities each attempt already produces

The adaptive rules can be computed from the corrector's iterates and tangent;
Step 8b must retain and log the necessary quantities explicitly. Write Y_j =
[Z_j; ε_j] for corrector iterates, with Y_0 the predictor and norms measured in
the masked extended metric.

| Symbol     | Meaning                                                              | Cost                                                   |
| ---------- | -------------------------------------------------------------------- | ------------------------------------------------------ |
| k          | Bordered-Newton iterations to convergence                            | free                                                   |
| ‖δ₁‖, ‖δ₂‖ | First and second Newton step norms in the masked extended metric     | free                                                   |
| ω          | ‖Y_k − Y\_{k−1}‖ / ‖Y_k − Y_0‖, for k ≥ 2                            | free                                                   |
| ϑ          | Angle between consecutive tangents (the S-metric of `eq:hh-tangent`) | free, since the new tangent reuses the factored matrix |

Every proposed rule produces a deceleration factor f and sets the next step to
Δs ← Δs/f. As in the book, f is clamped to \[½, 2\]: the step can at most double
or halve. Only the angle guard (f_angle ≥ 2) rejects a converged step: in
Algorithm 6.2.1 the iteration factor only shrinks the next step. (Fixed in
review: an earlier version also rejected on f_iter = 2, which discarded
converged steps that needed more than k̃ iterations.)

### 8.2 The book's methods

- **A. Asymptotic expansion (Georg; §6.1, Algorithm 6.1.10).** For an
  Euler–Newton method these hold as h → 0:

  - the contraction rate κ = ‖δ₂‖/‖δ₁‖ = κ₂h² + O(h³) (6.1.1–6.1.3);
  - the first corrector step δ = ‖δ₁‖ = δ₂h² + O(h³);
  - the tangent angle α = α₁h + O(h²) (6.1.6–6.1.8).

  Fixing nominal values κ̃, δ̃ and α̃ gives three step factors (6.1.5, 6.1.9).
  Take f = max{√(κ/κ̃), √(δ/δ̃), α/α̃}, which is the smallest of the three
  steps. The κ and δ tests can run inside the corrector after its second
  iteration, so a doomed step stops before it spends more iterations.
  **Assumption:** quadratically convergent Newton, which Lemma 6.1.2 needs. For
  a chord-type corrector κ is O(h) instead, and the rule becomes f = κ/κ̃ (book
  p. 49).

- **B. Error model (Den Heijer & Rheinboldt; §6.2, Algorithm 6.2.1).** Choose Δs
  so the corrector converges in a target number k̃ of iterations. It needs no
  asymptotic expansion, only an error model ψ for the corrector: ε\_{i+1} ≤
  ψ(ε_i).

  - **Linear model** ε\_{i+1} ≤ λε_i (6.2.13): λ ≈ ω^{1/(k−1)} and f =
    ω^{(k̃−k)/(2(k−1))} (6.2.12, 6.2.14).
  - **Superlinear model** ψ(ε) = ε^p (6.2.10, 6.2.11), with a closed-form f.
  - **h-dependent chord model** ε\_{i+1} ≤ λh^q ε_i: f^{2+qk̃} =
    ω^{(k̃−k)/(k−1)} (6.2.15, 6.2.16).
  - When k = 1, ω is undefined; take f = ½, so the step doubles (Algorithm
    6.3.11). A failed corrector halves Δs.

- **C. Variable-order predictor (§6.3, Algorithm 6.3.11).** Replace the Euler
  (tangent) predictor with a degree-q interpolating polynomial through past
  points. Choose q and Δs from the error estimate e(h, n, q) = ε_tol (6.3.6,
  6.3.7), cap the step at 2Δs (6.3.9), and adapt ε_tol toward k̃ iterations
  (6.3.10).

- **Landing (§9.2, Algorithm 9.2.3).** Newton steplength adaptation on f(u) = ε
  − 1 gives Δs = (1 − ε_k)/ψ\_{k,ε}, starting when f changes sign. This is the
  landing rule `pseudoArclength` already uses; keep it.

### 8.3 Fit to this problem

- **Our corrector is not exact Newton.** The Gauss–Newton 𝒢_Z drops the
  γ-weighted constraint curvature, and 𝒢_ε drops a mixed derivative. The
  analytic first-derivative formulas are evaluated by numerical propagation.

  Convergence can become linear or stall; quadratic convergence and its κ ∝ h²
  premise are not guaranteed. The linear model of method B is a working
  approximation, not a guarantee.

- **Residual evaluations dominate the cost.** Each evaluation propagates every
  segment with its STM (§5.8), including the evaluation at a predictor that
  needs zero corrections. Method B uses iteration count as a proxy; measure
  total evaluations, including rejected attempts.

- **Method A's angle factor is a curvature guard.** For a smooth path the
  tangent angle is O(h); use it where the path turns, including folds in ε.

- **Method A's contraction test is a heuristic early abort.** A large κ after
  the second iteration signals a risky attempt, but does not prove failure.

- **Defer method C.** It pays off when steps are many and short. Revisit it only
  if Step 10 or Step 12 logs show hundreds of accepted steps per epoch.

### 8.4 Proposed rule (method B, with A's angle factor and early abort)

```text
inputs: target_iterations k̃ = 3, nominal_angle α̃ = 0.1 rad,
        max_contraction κ_max = 0.5, initial_step 0.02,
        min_step 1e-5, max_step 0.2, max_corrector_iterations 6
repeat
    predict along ψ_k with step Δs, capped at the target crossing (landing, §9.2)
    run the bordered Newton
        after iteration 2: if ‖δ₂‖/‖δ₁‖ > κ_max, abort the attempt
    if converged in k iterations:
        f_iter  = 1/2 if k ≤ 1, else ω^((k̃ − k)/(2(k − 1)))
        f_angle = ϑ/α̃
        f = clamp(max(f_iter, f_angle), 1/2, 2)
        if f_angle < 2: accept the point and set Δs ← min(Δs/f, max_step)
        else:           reject the attempt and set Δs ← Δs/2
    else (aborted or not converged):
        reject the attempt and set Δs ← Δs/2
    if Δs < min_step: stop and report (D5), except for a shortened target landing
until the point lands on ε = target
```

The tunables k̃, α̃ and κ_max are **starting guesses, not values from the
book**. The book leaves κ̃, δ̃ and α̃ to the problem at hand and the desired
safety. Calibrate them on the first real run (Step 10) by reading the log for k,
ω, κ and ϑ. The k = 0 case extends the k = 1 growth rule to a predictor already
satisfying both convergence tolerances; the current circular fixture exhibits
this case. When the denominator of κ is zero, log it as unavailable and skip the
early abort. When the denominator of ω is zero, log it as unavailable and hold
the step subject to the angle guard. Reject nonfinite metric calculations. A
valid ω = 0 uses the limiting power value. The log separates bordered
corrections from landing iterations and counts actual residual evaluations per
attempt, including landing and rejected attempts.

### 8.5 Code and math changes

- **`eq:hh-step-control`:** a new label in `ephemeris_halo_homotopy.tex` holding
  the rule above, citing [5] §6.1–6.2 and §9.2.

- **New options in `pseudoArclength`:**

  - `step_control`: `"adaptive"` (the default, per D8) or `"fixed"`;
  - `target_iterations`, `nominal_angle`, `max_contraction`, `min_step`,
    `max_step`.

  The fixed path stays bit-identical. Tests that pin the fixed step (for example
  the 5.12 step-count bound) pass `step_control = "fixed"` explicitly or are
  updated to the adaptive bound.

- **Log columns:** k, ω, κ, ϑ, f, accepted. They are needed for calibration.

- **Integration:** extend `continueHomotopy` to pass the adaptive options and
  preserve progress reporting on accepted and rejected attempts. Keep the
  existing predictor and corrected-point crossing checks for landing.

### 8.6 Tests (in `PseudoArclengthTest.m`, since split in two)

- **Circular-style flat path** (a linear toy requiring zero or one correction):
  the step doubles each time up to `max_step`, and the path lands exactly on the
  target in fewer steps than with the fixed step.
- **Fold toy** 𝒢 = ε − 4z(1 − z): the step shrinks near the fold, where ϑ is
  large, and grows away from it. The fold is still traversed.
- **Rejection:** use a toy whose corrector diverges for Δs above a threshold.
  The log shows rejections, halvings and then acceptance.
- **min_step stop:** a toy that always diverges stops with an informative reason
  and does not error.
- **Formula check:** for chosen k, k̃ and ω, f_iter equals ω^{(k̃−k)/(2(k−1))},
  and the clamp holds. Exercise zero-correction and zero/undefined-ratio cases.

## Sources

[1] Howell & Pernicka 1988; [2] Marchand, Howell & Wilson 2007; [3] Pavlak 2013,
§3.2.3.2; [4] Zimovan 2017; [5] Allgower & Georg 2003. Full citations are in the
old Artifact. The current state-Jacobian derivation is in the emframe primer.
