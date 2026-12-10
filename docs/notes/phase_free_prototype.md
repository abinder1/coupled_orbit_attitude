# Phase-free homotopy prototypes: plan and interface contract

Overnight prototype (2026-12-09/10) of the two controllers derived in
[`phase_free_homotopy_euclidean.tex`](../derivations/phase_free_homotopy_euclidean.tex)
and [`phase_free_homotopy_floquet.tex`](../derivations/phase_free_homotopy_floquet.tex).
The LaTeX notes are the math authority, and
`docs/derivations/validation/checkPhaseFreeHomotopy.m` holds a verified
reference implementation of the cost, gradient and Hessian (synthetic dynamics).
Everything here is a prototype: it lives in `experiments/phase_free_homotopy/`,
not in `toolbox/`.

## Branches

Both branch from `phase-free-continuation` and are worked in their own
worktrees. Nothing is pushed.

| Branch | Work |
|---|---|
| `phase-free-euclidean` | The shared solver core and the Euclidean run. |
| `phase-free-floquet` | The Floquet basis, metric and pins; it merges the core from `phase-free-euclidean` once that is committed, then runs. |

## Layout and ownership

| Path (under `experiments/phase_free_homotopy/`) | Branch |
|---|---|
| `+phaseFreeSupport/` (files not starting with `floquet`) | euclidean |
| `phaseFreeEuclidean.m` (driver script) | euclidean |
| `+phaseFreeSupport/floquet*.m` | floquet |
| `phaseFreeFloquet.m` (driver script) | floquet |

Tests live under the repository's `tests/unit/experiments/`
(`PhaseFreeEuclideanTest.m`, and a Floquet test next to it), so `buildtool`
runs them. Disjoint files keep the later merges conflict-free. Run outputs go to
`runs/phase_free_homotopy/<timestamp>_<metric>/` (git-ignored).

## Interface contract

**Fourier fit** (euclidean branch):
`fit = phaseFreeSupport.fourierFit(samples, period)` with `samples` m-by-N
equally spaced over one period starting at phase 0, and
`[value, d1, d2] = phaseFreeSupport.fourierEval(fit, theta)` returning m-by-k
values and first and second theta-derivatives for a 1-by-k unwrapped theta.

**Metric** (the only thing the Floquet form changes):
`metric_fn` is a handle `[W, W_p, W_pp] = metric_fn(theta)` for scalar
unwrapped Kepler-time phase `theta`, each 6-by-6, acting on the scaled state
error `S = L(tau) x - h(theta)` (eq:pfe-error). The Euclidean default is a
constant diagonal W with zero derivatives. The evaluator uses the general
formulas of the Floquet note (eq:pff-gradient, eq:pff-hessian,
eq:pff-epsilon), which reduce to the Euclidean ones when `W_p = W_pp = 0`.

**Start pins** (eq:pff-mode-pins): `start_pins` is a k-by-6 matrix P
(possibly empty). The solver adds the linear constraints
`P * (L(tau_1) x_1 - h(theta_0)) = 0` with their own multipliers.

**Solver entry point** (euclidean branch):
`setup = phaseFreeSupport.buildSetup(options)` loads DE440, corrects and fits
the halo, builds the mesh, the Kepler-time map, theta_0 and the start point;
`result = phaseFreeSupport.continuePhaseFree(setup, Name=Value)` with options
including `metric_fn`, `start_pins` and `m_sigma` returns the accepted path,
final variables, cost history, the phase correction delta and diagnostics.
The euclidean branch marks the commit that makes this usable with a message
starting `Core ready:`.

## Euclidean status (2026-12-09)

The core (`Core ready:` commit `44b9694`) passes `tests/unit/experiments/PhaseFreeEuclideanTest.m`
(central differences on the DE440 setup for both a constant and a synthetic
phase-dependent metric). The driver `phaseFreeEuclidean.m` and
`phaseFreeEuclideanSweep.m` start at the first lunar perigee with W = I and
m_sigma set from a slip fraction (eq:pfe-slip, default 0.1 of T). All 11 cases
tried reached epsilon = 1 in three accepted steps with no rejection: 2, 4, 8
and 16 revolutions (up to 193 days), slip fractions 0.01 to 1.0, 4 or 8
segments per revolution, and exact or Gauss-Newton H_dd. The closed-form
start is a root to 7e-9, so it needs no correction. At 2 revolutions the
phase-free optimum has J = 1.41e-5 against 2.08e-5 synchronous, and the saved
fixed-phase solution scores 1.72e-5 on this cost. |sigma| stays at or below
2e-2, and the smallest reduced-Hessian eigenvalue stays positive along every
path. Independent re-propagation gives continuity of 0.07 km or better. Open
item: small m_sigma needs a mesh fine enough for its closure time. The final
1e-9 polish integrates the segments at 1e-12 (`polish_ode`); at the
continuation's 3e-7 it stalled at the ODE noise floor on long runs. Run summary:
`runs/phase_free_homotopy/SUMMARY_euclidean.md` (git-ignored).
