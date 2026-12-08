# Single-epoch ephemeris halo homotopy: Step 10 results

## Scope and assessment

This is a single lunar-perigee experiment, not the eight-epoch sweep. The
retained trajectory starts at the perigee anchor and spans two revolutions,
with one revolution of padding on each side. The continuation deforms a
corrected CR3BP halo into a DE440 ephemeris-model trajectory. The default force
model includes eleven point-mass attractors (Sun, Mercury, Venus, Earth, Moon,
and Mars through Pluto barycenters) and a solar first-post-Newtonian term.

The four-segment trial
[`20261208_015542_954`](../../runs/ephemeris_halo/20261208_015542_954/report.md)
reached epsilon = 1 and passed the specified checks with an accepted-path
weighted cost below 1e-3. It used three accepted steps and no rejected attempts,
and took 374.7 s through validation and data preparation (figure export is
excluded). These results support proceeding to the Step 10 review gate, not a
claim of robust convergence at other epochs or long-term orbital stability.

The independent ballistic frame comparison is materially sensitive to
integration tolerance. In particular, a looser setting failed the same
1e-7 frame criterion on the same corrected solution. The successful 3e-14
absolute and relative tolerances are close to double-precision limits; passing
at that setting is an observed numerical check, not an error bound or proof of
frame accuracy.

## Configuration and outcome

| Quantity | Four-segment trial |
|---|---:|
| Perigee ET/TDB, seconds past J2000 | 851373154.155037999 |
| Perigee TDB calendar date | 2026-12-24 08:32:34.155 |
| Perigee anchor error | 0 s |
| CR3BP halo period | 2.78261470554 solver time units (12.08345 days) |
| Length / time scales | 384400 km / 375190.258893 s |
| Padded / retained revolutions | 4 / 2 (nominally 24.17 days retained) |
| Segments / revolution | 1 |
| Continuation ode113 relative / absolute tolerances | 1e-9 / 1e-9 |
| KKT residual / step tolerances | 1e-8 / 1e-7 |
| Initial / maximum pseudo-arclength step | 0.25 / 0.5 |
| Independent ode113 relative / absolute tolerances | 3e-14 / 3e-14 |
| Independent solver-unit acceptance threshold | 1e-7 |
| Accepted / rejected continuation attempts | 3 / 0 |
| Attempt residual evaluations | 21 |
| Maximum accepted-path weighted cost | 6.52056302533e-5 |
| Maximum segment state defect, infinity norm | 3.834414725e-10 |
| Maximum epoch defect, solver time | 1.776356839e-15 |
| Frame cross-check, solver infinity norm | 5.619709142e-10 |
| Ballistic-to-shooting maximum position deviation | 0.00592450419 km |
| Ballistic-to-shooting maximum velocity deviation | 3.52827167e-5 m/s |

The cost check evaluates every **accepted** path point after continuation; it
does not stop a run immediately if the cap is crossed. Here
`J = 0.5 * (x - x_ref)' * W * (x - x_ref)`, with weight 1 on patch states,
0 on durations, and 1e-3 on free epochs. The ballistic
deviations are diagnostics, not acceptance criteria. Segment defects are from
independently repropagating each segment with state-only pulsating dynamics.
The frame check compares a separately integrated inertial ballistic arc with
the transformed pulsating ballistic arc. The frame gate uses a mixed state
infinity norm in solver units; the plotted position difference alone is not
the gate metric. Dense-trajectory maxima are sampled, not analytically
maximized over continuous time.

The target landing includes the continuation algorithm's fixed-epsilon
corrector; no additional epsilon-one mesh or accuracy refinement was run.

The accepted continuation attempts were:

| Attempt | Epsilon | Arclength step | Corrector iterations | Elapsed (min) |
|---:|---:|---:|---:|---:|
| 1 | 0.249750043 | 0.25 | 3 | 1.7 |
| 2 | 0.749240365 | 0.5 | 4 | 3.0 |
| 3 | 1.000000000 | 0.251 | 7 | 6.1 |

## Visualizations

![Continuation path and cost](../../runs/ephemeris_halo/20261208_015542_954/dense-figures/path.png)

![Retained halo geometry](../../runs/ephemeris_halo/20261208_015542_954/dense-figures/geometry.png)

![Independent checks and ballistic deviation](../../runs/ephemeris_halo/20261208_015542_954/dense-figures/validation.png)

- [Continuation path and cost](../../runs/ephemeris_halo/20261208_015542_954/dense-figures/path.png)
  ([vector PDF](../../runs/ephemeris_halo/20261208_015542_954/dense-figures/path.pdf)):
  the sampled accepted path increases monotonically in epsilon, and the cost
  remains comfortably below the limit for this trial.
- [Retained geometry](../../runs/ephemeris_halo/20261208_015542_954/dense-figures/geometry.png)
  ([vector PDF](../../runs/ephemeris_halo/20261208_015542_954/dense-figures/geometry.pdf)):
  reference, corrected arcs and ballistic arc appear close on the plotted
  scale. The overlay alone does not establish accuracy.
- [Independent checks and ballistic deviation](../../runs/ephemeris_halo/20261208_015542_954/dense-figures/validation.png)
  ([vector PDF](../../runs/ephemeris_halo/20261208_015542_954/dense-figures/validation.pdf)):
  the segment defects are below the gate; the frame and ballistic differences
  grow toward the end of the retained arc.
- [MATLAB result and metadata](../../runs/ephemeris_halo/20261208_015542_954/perigee.mat),
  [console](../../runs/ephemeris_halo/20261208_015542_954/console.log), and
  [tolerance-study log](../../runs/ephemeris_halo/20261208_015542_954/tolerance-study.log).

Run outputs are local, ignored by Git, and must be retained separately from the
tracked report. The displayed figures use 160 samples per segment; rerunning
independent validation with that denser grid passed and retained the maxima
reported above. The original run used 40 samples per segment.

## Validation tolerance sensitivity

The following revalidates the *same* four-segment corrected solution, changing
both ode113 tolerances together. Pass/fail here refers to the independent
continuity and frame checks; the accepted-path cost is unchanged.

| RelTol = AbsTol | Max segment defect | Max frame error | Frame gate | Ballistic position (km) | Ballistic velocity (m/s) |
|---:|---:|---:|:---:|---:|---:|
| 1e-12 | 8.143778785e-10 | 2.349119025e-7 | fail | 0.0547746843 | 3.26115688e-4 |
| 3e-13 | 3.785741330e-10 | 2.993277970e-8 | pass | 0.000806946442 | 4.79319066e-6 |
| 1e-13 | 3.986423447e-10 | 5.691224592e-8 | pass | 0.0180073082 | 1.07216326e-4 |
| 3e-14 | 3.834414725e-10 | 5.619709142e-10 | pass | 0.00592450419 | 3.52827167e-5 |

The variation is nonmonotonic; small ballistic differences at one tolerance
should not be interpreted as reliably resolved physical stability. A separate
[eight-segment study](../../runs/ephemeris_halo/20261208_014148_490/tolerance-study.log)
also alternates pass/fail as tolerances change.

As an additional integrator cross-check, the same retained-arc initial state
was propagated with MATLAB's `ode89` independently in pulsating and inertial
coordinates. The ballistic position deviation uses the original ode113
shooting arcs for comparison:

| ode89 RelTol = AbsTol | Frame error | Ballistic position (km) | Ballistic velocity (m/s) |
|---:|---:|---:|---:|
| 1e-12 | 5.989197249e-9 | 0.00693855547 | 4.13220847e-5 |
| 1e-13 | 5.130404990e-10 | 0.00560288717 | 3.33679943e-5 |
| 3e-14 | 2.024355128e-10 | 0.00578234243 | 3.44366470e-5 |

These are encouraging independent-integrator checks, not a rigorous bound;
they do not repeat the segment-continuity checks with ode89. The
[solver-study log](../../runs/ephemeris_halo/20261208_015542_954/solver-study.log)
and MAT data preserve the numerical results.

## Trial history

Times are actual observed elapsed times, not controlled benchmarks; the
configurations, integration tolerances and machine contention differ. Costs
sum over patch variables, so values from different segment counts are not
grid-independent measures of proximity.

| Run | Segments | Outcome |
|---|---:|---|
| [20261207_231952_623](../../runs/ephemeris_halo/20261207_231952_623/console.log) | 32 | Interrupted during initial work, before any completed continuation attempt. |
| [20261207_232509_392](../../runs/ephemeris_halo/20261207_232509_392/report.md) | 32 | Deliberately interrupted at 58.8 min; last accepted epsilon 0.049906644, then two rejected attempts. |
| [20261208_002450_811](../../runs/ephemeris_halo/20261208_002450_811/report.md) | 16 | Deliberately interrupted around 60 min; last accepted epsilon 0.609140320, ten accepted and three rejected attempts. It slowed rather than reversing direction. |
| [20261208_011223_038](../../runs/ephemeris_halo/20261208_011223_038/report.md) | 8 | Reached epsilon 1; independent checks passed at 1e-12, 743.6 s through validation; final cost 1.73365193062e-4. |
| [20261208_012836_682](../../runs/ephemeris_halo/20261208_012836_682/report.md) | 8 | Interrupted by the session; last accepted epsilon 0.599519610 at 6.3 min. |
| [20261208_012855_061](../../runs/ephemeris_halo/20261208_012855_061/report.md) | 4 | Interrupted by the session; last accepted epsilon 0.998980424 at 6.1 min. |
| [20261208_014148_490](../../runs/ephemeris_halo/20261208_014148_490/report.md) | 8 | Reached epsilon 1 and passed the accepted-path cost and independent gates at 1e-12; 698.8 s. The tolerance study reveals a failure at 3e-13. |
| [20261208_014149_543](../../runs/ephemeris_halo/20261208_014149_543/report.md) | 4 | Reached epsilon 1 and passed cost, but failed the 1e-7 frame gate at 1e-12; 452.8 s. Revalidation at 1e-13 and 3e-14 passed. |
| [20261208_015542_954](../../runs/ephemeris_halo/20261208_015542_954/report.md) | 4 | Reached epsilon 1 and passed cost and independent checks at 3e-14; 374.7 s. |
| [20261208_020441_594](../../runs/ephemeris_halo/20261208_020441_594/report.md) | 4 | Cleared-workspace standard demo with committed defaults repeated the same result and passed all checks; 430.3 s. |
| [20261208_021302_448](../../runs/ephemeris_halo/20261208_021302_448/report.md) | 4 | Initial step 0.5, maximum 1; reached epsilon 1 and passed at 3e-14 in 357.7 s, using 20 attempt residual evaluations. The second step stopped just short of 1, requiring a third landing attempt. |
| [20261208_022010_685](../../runs/ephemeris_halo/20261208_022010_685/report.md) | 4 | Initial step 1.1 targeted direct landing; rejected after contraction ratio 1.3867 exceeded the 0.5 limit. Adaptive fallback reached epsilon 1 and passed the gates; the rejected attempt is not evidence that a one-step solution converged. |
| [20261208_022705_259](../../runs/ephemeris_halo/20261208_022705_259/report.md) | 4 | Continuation tolerances 1e-8, initial step 0.5: reached epsilon 1 and passed all gates in 281.7 s, with 20 attempt residual evaluations. Maximum segment and frame errors were 3.810471e-9 and 8.457742e-10; max cost was 6.52056288349e-5. |

## Context and limitations

Zimovan-Spreen et al.'s [NASA baseline-orbit work](https://ntrs.nasa.gov/citations/20230010734)
uses multiple-shooting correction to construct long-duration ephemeris-model
NRHO baselines. Nunes et al.'s
[trajectory-design study](https://ar5iv.labs.arxiv.org/html/2510.18474) uses
multiple-shooting-like continuity and proximity to CR3BP structures. These
are motivation for reporting continuity and reference displacement; neither
validates this experiment or implies that the methods and force models are
identical.

This result uses finite-difference dynamics sensitivities and a Gauss-Newton
approximation. One lunar epoch, one seed and the tested tolerances do not
establish global convergence. The DE440 granule-edge study and the other
epochs remain for Steps 11 and 12, subject to approval.
