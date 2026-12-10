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

## Floquet status (2026-12-09)

Branch `phase-free-floquet` (worktree `phase-free-floquet-4872f6`), core merged
from 44b9694. Code: `+phaseFreeSupport/floquet*.m`, driver `phaseFreeFloquet.m`,
tests `tests/unit/experiments/PhaseFreeFloquetTest.m` (9 pass). Basis on the DE440 halo
(mu 0.0121505844, P_K 2.7826147): multipliers 1, 1, e^{±1.83i}, 267.4, 0.00374;
kappa(E) 3.4 to 13.9; the 512-sample fit of Z inverts E to 2e-13 off-sample.
Same setup as the Euclidean run (first perigee, 2 revolutions, 8 segments,
q = 4, m_sigma = 0.144), d1 = orbit-mean h'^T h' = 0.465 so the phase closure
time matches. All four cases reach epsilon = 1 in three accepted steps, none
rejected (about 20 to 40 s each):

| case | D | J | max abs S | max pos. err. (km) | min reduced eig |
|---|---|---|---|---|---|
| a | (d1, s, 0.1s, 0.1s, 10s, 0.1s), s = 0.039 (mean tr W_F = 6) | 3.2e-6 | 1.45e-2 | 2482 | 1.3e-4 |
| b | as a with dc = ds = 0, pinned | 3.2e-6 | 9.9e-3 | 2279 | 7.8e-4 |
| c | (d1, 1, 0.1, 0.1, 10, 0.1) | 1.75e-5 | 1.06e-2 | 1711 | 1.25e-3 |
| d | as c with dc = ds = 0, pinned | 1.73e-5 | 7.5e-3 | 1762 | 1.26e-3 |
| Euclidean | W = I | 1.41e-5 | 8.2e-3 | 1881 | 9.0e-4 |

Each solution has the lower cost under its own metric (cross-evaluation in
the reports), which is what a minimizer should show. Pinning the zero-weight
modes removes the weak stable-mode start offset (c6(tau1) from 1e-2 to 0)
and, at small weights, raises the smallest reduced-Hessian eigenvalue
sixfold. The 2-revolution problem is easy for every metric: at 4 and 6
revolutions (16 and 24 segments) the Euclidean, case c and case d runs also
reach epsilon = 1 in three steps, with Floquet max |S| slightly below the
Euclidean one. Reports: `runs/phase_free_homotopy/*_floquet_{a,b,c,d,stress}/`
(git-ignored).

### Floquet stress sweeps (2026-12-09)

`experiments/phase_free_homotopy/phaseFreeFloquetSweep.m` runs each setting
with three metrics: Euclidean W = I, Floquet c D = (d1, 1, 0.1, 0.1, 10, 0.1)
and Floquet d (as c with dc = ds = 0 and start pins). 90 runs; outputs in
`runs/phase_free_homotopy/*_floquet_sweep_*/summary.md` (git-ignored).

| sweep | range | outcome |
|---|---|---|
| span | 2, 4, 8, 12, 16 revolutions | all reach epsilon = 1 in 3 steps |
| m_sigma | slip fraction 0.3 to 1e-4 (4 rev) | all pass |
| one-shot | fixed step 0.25, 0.5, 1 (4 rev) | all pass, including epsilon 0 to 1 in one Newton solve |
| start phase | theta0 = 0, P/4, P/2, 3P/4 (4 rev) | all pass |
| perigee | perigees 1 to 4 (4 rev) | all pass |
| combined | 8 or 16 rev x slip 0.1 or 0.003 x one step of 1 | all pass |
| center weight | dc = 0 (pinned), 1e-3, 1e-2, 0.1, 1, 10 (8 rev) | dc = 1e-3 stalls at epsilon 0.56; the rest pass |

- Small m_sigma is where the Floquet metric helps: at slip 1e-3 to 1e-4 the
  smallest reduced-Hessian eigenvalue is 6e-5 (Floquet) against 6e-6
  (Euclidean), and |sigma| stays below 0.07 against 0.10. The advantage is
  gone at 16 revolutions with slip 0.003 (all near 3e-6).
- Max |S| is within about 10 % across metrics everywhere; Euclidean J is
  usually somewhat lower (it is measured in a different metric).
- Small positive center weights fail. Without pins the center pair has
  reduced-Hessian eigenvalues of about 0.032 dc. The path stays smooth and
  its smallest eigenvalue grows, so this is not a fold or bifurcation: the
  corrector stops contracting. The stall epsilon moves with dc: 0.34 at
  3e-4, 0.56 at 1e-3, and 3e-3 passes after two rejected steps. Working
  explanation: the Gauss-Newton H_xx in kktSystem drops O(|S|) terms that
  exceed the soft center stiffness. The observed growth (about sqrt(dc)) is
  not yet explained. Rule: pin a mode (d = 0) or give it d >= 1e-2, nothing
  in between. Logs: `runs/phase_free_homotopy/*_floquet_dc_diagnosis/`.
- Core fix on this branch (3d6abe3): the Kepler-time event in buildSetup is
  no longer terminal, so deval covers tau_1 + T (it failed at 12 revolutions).
  Port it to the Euclidean branch.

### Exact H_xx test (2026-12-10)

Test of the Gauss-Newton explanation for the small-dc stall, with
`continuePhaseFree(..., 'hxx_mode', 'finite_difference')` (1fadaf1): Hxx is
replaced by central differences of the Lagrangian gradient gx + Dc' gamma,
which adds both the second-order flow terms and the constraint Hessian that
kktSystem omits. Logs and scripts: `runs/phase_free_homotopy/*_floquet_dc_diagnosis/`.

- At the dc = 1e-3 stall point (epsilon 0.5598, 8 revolutions) the exact and
  Gauss-Newton Hxx differ by 0.17 (|Hxx| = 24); the difference is the same at
  steps 1e-4 and 1e-5, and 2e-5 at epsilon = 0 where S = 0. The exact reduced
  Hessian is positive definite (smallest eigenvalues 5.9e-5, 1.6e-4).
- Fixed-epsilon Newton at epsilon 0.57 from that point: Gauss-Newton
  residuals 1.8e-4, 5e-6, 1e-5, ... 1e-3 (diverges); exact Hxx 1.8e-4,
  5e-7, 7e-9, 5e-9 (quadratic).
- Full continuation with exact Hxx: dc = 1e-3 reaches epsilon = 1 in three
  accepted steps, no rejections (Gauss-Newton stalled at 0.56). dc = 3e-4
  (Gauss-Newton stalled at 0.34) reaches epsilon = 1 in four accepted steps,
  no rejections, smallest reduced eigenvalue 1.05e-4 at the end (18 min).
  dc = 1e-4: **paused** to reduce machine
  load (it had reached 0.35 before the crash); restart later with
  `dcexact(1e-4)` from the diagnosis folder.
- Cost: 12 extra cost evaluations per Jacobian, about 10x slower (20 min
  against 2 min at 8 revolutions). A cheaper exact Hxx would need
  second-order state-transition terms, or switching to the exact block only
  when the corrector stops contracting.
