# Phase-free halo continuation: progress and handoff

## Status and scope

Work is paused on `phase-free-continuation`, branched from the merged `main`
at `5d32941`. The reference curve checkpoint was committed as `a0279d3` and
approved. The KKT cost-hook checkpoint was committed as `dcab388` and awaits
user review. The existing fixed-phase continuation remains the default; no
phase-free continuation or DE440 ablation has been implemented or run.

The original eight-step phase-free proposal was revised with the user: phases
are **nested local projections**, not additional KKT unknowns. The user has
subsequently restored the continuous integral shape cost; the earlier
unweighted patch sum was not an approved replacement. The revised integral
design, its derivatives, projection, continuation plumbing, metrics and
experiments remain to be worked out and reviewed at checkpoints.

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

## Mathematical design: integral restored

At each trajectory time, convert solver-time velocity to Kepler-time
velocity. Let $h(\theta)$ be the periodic CR3BP halo and $S$ a positive
diagonal state metric:

$$
\widehat{x}(\tau;X) =
\begin{bmatrix}
\rho(\tau;X) \\
v(\tau;X) / \bar{n}(\tau)
\end{bmatrix},
\qquad
r(\tau;X) = \widehat{x}(\tau;X) - h(\theta(\tau;X)).
$$

At each evaluation time, the unwrapped $\theta$ is a locally closest phase
selected independently of the phase regularizer. Its normality condition and
local curvature are

$$
h'(\theta)^{\mathsf T} S r = 0,
\qquad
a =
h'(\theta)^{\mathsf T} S h'(\theta)
- h''(\theta)^{\mathsf T} S r > 0.
$$

The shape cost is an **integral over the propagated trajectory**, not an
unweighted sum at patch points:

$$
J_{\mathrm{shape}}(X) =
\frac{1}{2}\int_{\mathcal T} r(\tau;X)^{\mathsf T} S r(\tau;X)\,d\tau.
$$

Here $\mathcal T$ denotes the selected trajectory time domain; its exact
scope, integration measure and normalization need user review before
implementation. The time integral must account for the propagated segments
between patches, and its numerical approximation must be checked for
quadrature convergence. An unweighted patch sum is not equivalent to this
integral.

The previously discussed phase-increment and epoch penalties were

$$
J(X) = J_{\mathrm{shape}}(X)
+ \frac{w_\theta}{2}\lVert D\theta_{\mathrm{patch}}
  - D\theta_{\mathrm{ref}}\rVert^2
+ \frac{w_\tau}{2}\sum_{i\geq 2}
  (\tau_i-\tau_{\mathrm{ref},i})^2.
$$

$D$ takes first differences. Whether these discrete penalties remain as
written alongside the integral, or should themselves be reformulated, needs
user review. Durations remain unweighted by a separate penalty; the first
epoch remains fixed, and the existing optional retained-epoch anchor remains
available. $w_\tau$ stays strictly positive under the current API. The user
selected the $S$-weighted projected phase for both state-distance and position
distance reporting; the position distance is evaluated at that same phase.

At a smooth local projection, the implicit phase sensitivity is

$$
B = \frac{\partial \widehat{x}}{\partial X},
\qquad
T = \frac{\partial\theta}{\partial X}
= \frac{h'(\theta)^{\mathsf T} S B}{a}.
$$

The reduced integral's gradient and Gauss--Newton approximation must be
derived for the chosen integration measure, numerical quadrature and
variable segment boundaries. They must include propagation sensitivities and
any contributions from changing epochs, durations or integration limits.
The earlier patch-sum gradient and Hessian do not apply unchanged.

The propagated interior states also depend on the homotopy parameter
$\epsilon$. Consequently the integral cost generally depends on $\epsilon$,
and its gradient contributes to the KKT residual's $\epsilon$ derivative.
The current cost hook receives only `variables`, and `kktResidual` currently
uses a zero cost contribution to that derivative. Both must be revisited for
the integral; the existing omission of mixed constraint derivatives is a
separate Gauss--Newton approximation.

This differs materially from optimizing free phases jointly with the phase
penalty: in the latter formulation normality is not generally implied by
phase stationarity. Here normality is imposed by the inner projection. Large
$w_\theta$ constrains phase increments, not the global phase shift, unless an
additional phase anchor is explicitly introduced. No such anchor has been
approved.

### Integral implementation considerations

The integral was replaced by a patch sum in the supplied implementation
proposal; no numerical experiment established that the integral was
unsuitable. It should not have been treated as an approved substitution.

- Integrating the objective and its derivatives requires interior segment
  states and sensitivities, accurate quadrature, and projection at interior
  points. This may cost more than evaluating patches alone.
- Moving segment durations and epochs affect the integration limits and
  sensitivities. The explicit epsilon dependence also affects the
  continuation tangent, as noted above.
- Local projections can become ambiguous or ill-conditioned near focal
  points, and the numerical reference has small seams. These are projection
  issues, not evidence that an integral objective is invalid.
- An unnormalized integral changes with arc duration; normalization and the
  domain must be chosen deliberately. Its numerical value is not directly
  comparable to the prior unweighted patch-cost benchmark.

## Projection and continuation decisions

- Initialize the unwrapped phases from the reference patches' `kepler_times`.
  Track each patch's last accepted phase. Hold these seeds fixed throughout an
  attempted correction; update them only after acceptance. How those seeds
  guide the local projections between patches remains to be designed.
- Accept only a numerically verified local minimum with positive, safely
  nonzero projection curvature. A small or nonpositive $a$ is a projection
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

1. Agree on the integral's measure, domain, normalization and penalties, then
   derive and review the segment-integral formulation and its sensitivities.
   Implement and independently test local weighted projection, branch tracking,
   quadrature convergence and the reduced cost, including finite-difference
   gradient checks and appropriate Gauss--Newton checks. Update the cost hook
   and continuation derivative to handle explicit epsilon dependence.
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
