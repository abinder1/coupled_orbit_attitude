# Phase-free halo continuation: progress and handoff

## Status and scope

Work is paused on `phase-free-continuation`, branched from the merged `main`
at `5d32941`. The reference curve checkpoint was committed as `a0279d3` and
approved. The KKT cost-hook checkpoint was committed as `dcab388` and awaits
user review. The existing fixed-phase continuation remains the default; no
phase-free continuation or DE440 ablation has been implemented or run.

The user restored the integral shape cost and chose nested local projections.
The [integral implementation plan](phase_free_integral_implementation_plan.md)
records the subsequent decisions, proposed derivatives and review gates.
The phase-free continuation solver itself has not been implemented.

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

## Current design and remaining work

**Superseded in part (2026-12-09).** The design now follows
[`phase_free_homotopy_euclidean.tex`](../derivations/phase_free_homotopy_euclidean.tex):
a continuous error $E=[\sigma;S]$ with a penalty on the phase *rate*, a
reference phase optimized jointly with the trajectory (discretized directly,
not projected per point), and a Fourier reference. Its Floquet-mode variant,
with per-mode weights, is
[`phase_free_homotopy_floquet.tex`](../derivations/phase_free_homotopy_floquet.tex). It is checked by finite differences in
`docs/derivations/validation/checkPhaseFreeHomotopy.m`. The fixed mesh, fixed
duration and start-phase pin below carry over; the "no phase-rate penalty" and
"nested local projections" decisions below do not. Nothing is implemented.

The planned cost is the time-averaged integral of the weighted distance to
the halo, using local projected phases. The caller specifies a fixed duration
in days; the entire phase-free arc is retained on a uniform fixed-time mesh.
There is no phase or epoch penalty. The initial projected phase is pinned,
while subsequent phase may drift; phase order is guarded at patch points.

The [implementation plan](phase_free_integral_implementation_plan.md)
details adaptive quadrature, the approximate Gauss--Newton epsilon derivative,
projection failures, tests, and remaining review decisions. The original
patch-sum formulation and phase-weight ablation are superseded. No slow
DE440 ablation, push, PR or merge is approved.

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
