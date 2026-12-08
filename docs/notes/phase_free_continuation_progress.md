# Phase-free halo continuation: progress and handoff

## Status and scope

Work is paused on `phase-free-continuation`, branched from the merged `main`
at `5d32941`. The reference curve checkpoint was committed as `a0279d3` and
approved. The KKT cost-hook checkpoint was committed as `dcab388` and awaits
user review. The existing fixed-phase continuation remains the default; no
phase-free continuation or DE440 ablation has been implemented or run.

The original eight-step phase-free proposal was revised with the user: phases
are **nested local projections**, not additional KKT unknowns. The design below
is approved, but its projection, cost, continuation plumbing, metrics and
experiments remain to be implemented and reviewed at checkpoints.

## Implemented

- `coa.orbit.haloCurve` builds a periodic CR3BP reference evaluator from a
  supplied corrected state, period and mass ratio. It integrates one period at
  `RelTol = AbsTol = 1e-13`, stores 256 intervals by default, wraps phase, and
  propagates from the nearest stored sample. It checks full-period closure in
  the state infinity norm against `1e-11`.
- First and second curve outputs are computed analytically using the CR3BP
  vector field and its state Jacobian. Finite differences are used only to
  test them. `eq:hh-halo-curve` documents the equations.
- A numerical orbit does not close exactly; restarting from different samples
  can also introduce small jumps. Thus derivatives are flow derivatives, not
  exact derivatives at every numerical seam. For the standard corrected halo,
  measured closure was approximately `1.9e-12`. A central-difference check at
  the period seam with step `1e-5` differed from the analytic flow by about
  `9.6e-8`; the seam test uses `1e-6`, while off-seam tests use `1e-8`.
- Existing symmetric half-period single shooting already met the `1e-11`
  closure target on the standard and DE440-mass-ratio fixtures. An exploratory
  full-period correction reduced a seam check in some iterations but was
  sensitive to the propagation used; it was not integrated into the corrector.
- The new optional `kktResidual` cost callback accepts a cost gradient, sparse
  symmetric Hessian and scalar cost. Custom problems specify `variable_count`;
  the original diagonal-weight path remains the default.

## Approved mathematical design

For each patch, convert solver-time velocity to Kepler-time velocity. Let
$h(\theta)$ be the periodic CR3BP halo and $S$ a positive diagonal state
metric:

$$
\widehat{x}_i =
\begin{bmatrix}
\rho_i \\
v_i / \bar{n}(\tau_i)
\end{bmatrix},
\qquad
r_i = \widehat{x}_i - h(\theta_i).
$$

Each unwrapped $\theta_i$ is a locally closest phase selected independently
of the phase regularizer. Its normality condition and local curvature are

$$
h'(\theta_i)^{\mathsf T} S r_i = 0,
\qquad
a_i =
h'(\theta_i)^{\mathsf T} S h'(\theta_i)
- h''(\theta_i)^{\mathsf T} S r_i > 0.
$$

The reduced cost is

$$
J(X) =
\frac{1}{2}\sum_i r_i^{\mathsf T} S r_i
+ \frac{w_\theta}{2}\lVert D\theta - D\theta_{\mathrm{ref}}\rVert^2
+ \frac{w_\tau}{2}\sum_{i\geq 2}
  (\tau_i-\tau_{\mathrm{ref},i})^2.
$$

$D$ takes first differences. Durations remain unweighted; the first epoch
remains fixed, and the existing optional retained-epoch anchor remains
available. $w_\tau$ stays strictly positive under the current API. The user
selected the $S$-weighted projected phase for both state-distance and position
distance reporting; the position distance is evaluated at that same phase.

The phase penalty changes the shooting-variable gradient. Define the patch
state Jacobian $B_i$ and the projected phase Jacobian $T_i$ by

$$
B_i = \frac{\partial \widehat{x}_i}{\partial X},
\qquad
T_i = \frac{\partial\theta_i}{\partial X}
= \frac{h'(\theta_i)^{\mathsf T} S B_i}{a_i}.
$$

Stack the $T_i$ rows into $T$, and let $E$ select the free epochs from $X$;
$\tau_{\mathrm{ref}}$ contains their reference values. Implicit differentiation
gives the reduced gradient

$$
\nabla J =
\sum_i B_i^{\mathsf T} S r_i
+ w_\theta T^{\mathsf T}D^{\mathsf T}(D\theta-D\theta_{\mathrm{ref}})
+ w_\tau E^{\mathsf T}(EX-\tau_{\mathrm{ref}}).
$$

Writing $R_i = B_i-h'(\theta_i)T_i$, the proposed sparse Gauss--Newton
approximation is

$$
H_{\mathrm{GN}} =
\sum_i R_i^{\mathsf T} S R_i
+ w_\theta T^{\mathsf T}D^{\mathsf T}DT
+ w_\tau E^{\mathsf T}E.
$$

It omits residual-weighted second derivatives and is not the exact Hessian at
arbitrary residuals.

This differs materially from optimizing free phases jointly with the phase
penalty: in the latter formulation normality is not generally implied by
phase stationarity. Here normality is imposed by the inner projection. Large
$w_\theta$ constrains phase increments, not the global phase shift, unless an
additional phase anchor is explicitly introduced. No such anchor has been
approved.

## Projection and continuation decisions

- Initialize the unwrapped phases from the reference patches' `kepler_times`.
  Track each patch's last accepted phase. Hold these seeds fixed throughout an
  attempted correction; update them only after acceptance.
- Accept only a numerically verified local minimum with positive, safely
  nonzero projection curvature. A small or nonpositive $a_i$ is a projection
  failure; dropping the curvature term would not make the implicit derivative
  valid. Local checks do not prove global closest-point uniqueness.
- A failed projection during a line-search trial rejects that trial. A failed
  predictor or corrector rejects the continuation attempt. Adaptive mode may
  reduce and retry; fixed-step mode stops with the projection-failure reason,
  preserving its existing semantics. Do not mask unrelated errors.
- Keep projected phases monotonically increasing at accepted points, as in the
  original proposal. This guard does not prove projection uniqueness or avoid
  every focal-distance issue. Account explicitly for the evaluator's small
  numerical seams and possible branch changes.
- Preserve the one-correction reference gate, fixed-epoch anchor, progress
  events, and the existing fixed-phase behavior. Unknowns remain
  `[X; multipliers]`; no phase columns are added to the KKT system.

## Remaining work and gates

1. Implement and independently test local weighted projection, branch
   tracking and the reduced cost, including finite-difference gradient checks
   with nonzero phase-penalty residual and Gauss-Newton checks at zero residual.
2. Integrate the opt-in `phase_free` mode and projection-failure handling into
   the continuation and correctors. The intended options are `cost`
   (default `fixed_phase`), `phase_weight` (default 1), `state_metric`
   (default six ones), and the required phase-free `reference_orbit` with
   `state`, `period`, and `mu`. Return final phases and diagnostics. Verify
   fixed-phase results remain unchanged and test retries, rejected trials,
   seed updates, monotonicity, failure reporting and the fixed-epoch anchor.
3. Update derivation, nomenclature, citations, guide and changelog for the
   actual reduced formulation; preserve equation-to-code traceability.
4. Implement experiment metrics and reporting. Apolune/lobe grouping, angular
   spread, x-z crossing correspondence, projection tolerances and whether
   each metric covers the retained or padded arc still require user decisions.
5. Add experiment options without running DE440 ablations. The proposed
   ablation compares fixed phase with phase weights 10, 1 and 0.1, optionally
   also zero with a larger epoch weight. These runs are **gated on explicit
   user approval**. Do not push, open a PR or merge without approval. Use
   atomic commits and review gates.

Run `buildtool clean test` as the full gate. Its existing tests invoke short
circular-fixture demos; the user approved those automated fixture tests. No
standalone slow demo or DE440 ablation is approved before the ablation gate.

## Validation and related artifacts

- The latest `buildtool clean test` passed all 417 tests, with zero Code
  Analyzer errors and two warnings. MISS_HIT passed on the modified MATLAB
  files; the updated derivation compiled with `pdflatex`.
- The prior continuity-polished long-halo dataset is in
  [`data/ephemeris_halo/`](../../data/ephemeris_halo/README.md). It met the
  reported patch continuity measurements, but its independent long-arc frame
  check failed; it must not be presented as fully validated.
- The `1e-3` weighted cost is a shape benchmark, not an absolute homotopy
  success criterion. The user does not require a single long propagation to
  reproduce the multiple-shooting trajectory.
