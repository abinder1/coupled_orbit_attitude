# Single-epoch ephemeris halo homotopy: Step 10 results

The `runs/ephemeris_halo/` paths below are local-only: the experiments write
them on the machine that ran them and `runs/` is git-ignored, so the repository
keeps only the numbers quoted here.

## Scope and assessment

This is a single lunar-perigee experiment, not the eight-epoch sweep. The
retained trajectory starts at the perigee anchor and spans two revolutions, with
one revolution of padding on each side. The continuation deforms a corrected
CR3BP halo into a DE440 ephemeris-model trajectory. The default force model
includes eleven point-mass attractors (Sun, Mercury, Venus, Earth, Moon, and
Mars through Pluto barycenters) and a solar first-post-Newtonian term.

The later 12-revolution experiments used a reference propagated sequentially
from one revolution to the next. Inspection showed that reference departing far
from the halo, so those long-run continuations do not establish an
eight-revolution halo-shaped result. The revised experiment stacks the corrected
periodic halo by revolution, adjusting velocities for the local Kepler rate and
checking closure. At the same DE440 epoch, independent state-only propagations
of all 12 stacked segments gave a maximum patch defect of 1.576e-12 in solver
units and a maximum position defect of 0.284 mm. This is a reference check, not
an epsilon-one homotopy result.

With the stacked reference, the 12-segment trial
`runs/ephemeris_halo/20261208_170053_311/report.md` reached epsilon one in nine
accepted steps without rejections. Its maximum weighted cost was 1.461e-4; the
original 1e-3 value was a shape benchmark. It failed independent validation: the
maximum segment defect was 2.457e-7 against the 1e-7 threshold, and the long-arc
frame discrepancy was 1.341e-3. A ballistic integration from the retained
initial state diverged from the patched curve by up to 1.296 million km. At
validation tolerances 1e-12 and 1e-13, the segment defect remained about
2.457e-7 while the frame discrepancy was respectively 6.585e-3 and 4.455e-3;
these checks do not determine the true trajectory error. Accepted-step images
and patch data are preserved in the run's `continuation-frames/`.

The cause of that segment defect is the corrector's stopping rule, not the 2e-7
integration tolerance: with `residual_tolerance` 3e-5 it accepts a KKT residual,
and so a continuity defect, of up to 3e-5. `ephemerisHaloLongBaseline` now
corrects only the epsilon-one point further, to 2e-8 (`landing_tolerance`). On
Dec 22 2026, both with nine accepted steps and no rejections:

| Long baseline run                        | Before the change | After the change |
| ---------------------------------------- | ----------------: | ---------------: |
| Maximum segment defect (gate 1e-7)       |          2.458e-7 |         4.330e-8 |
| Maximum weighted cost                    |          1.461e-4 |         1.461e-4 |
| Attempt residual evaluations             |                29 |               42 |
| Elapsed, with other MATLAB runs going on |             421 s |            518 s |
| Frame discrepancy                        |          2.265e-4 |            1.719 |
| Validation                               |              fail |             pass |

The remaining 4.3e-8 is the 2e-7 integration tolerance's own error. The frame
discrepancy is reported, no longer a gate, for this run only (Andrew, Dec 22
2026). The halo's unstable multiplier is about 267 per revolution, so over eight
revolutions round-off grows past any useful threshold; a value of 2e-4 in one
run and 1.7 in the next says nothing about the frame maps.

A separate continuity-only endpoint correction, keeping the perigee anchor and
starting from that result, reduced the independently checked maximum segment
defect to 3.540e-10 and maximum position defect from 54.3 m to 8.4 cm. The cost
changed from 1.46066100938e-4 to 1.46066221061e-4. This post-processing step did
not enforce least-change stationarity, and the long-arc frame discrepancy
remained 1.505e-2. The corrected patches and checks are saved in
`continuity-polished.mat`; neither the original nor the polished result
establishes a validated uninterrupted eight-revolution trajectory.

The four-segment trial `runs/ephemeris_halo/20261208_015542_954/report.md`
reached epsilon = 1 and passed the specified checks with an accepted-path
weighted cost below 1e-3. It used three accepted steps and no rejected attempts,
and took 374.7 s through validation and data preparation (figure export is
excluded). These results support proceeding to the Step 10 review gate, not a
claim of robust convergence at other epochs or long-term orbital stability.

The fastest passing trial observed so far is the cleared-workspace standard demo
`runs/ephemeris_halo/20261208_043927_763/report.md`: 118.1 s through validation,
with one direct landing, eight attempt residual evaluations, maximum accepted
cost 6.5205695833e-5, segment defect 9.129579e-8 and frame error 2.491162e-9. It
used a 3e-7 continuation integration tolerance and raised the initial
contraction guard to 1.5. Its segment defect is within about 9% of the 1e-7
gate; the current code gives 6.171e-8 with the same settings and cost. The 2e-7
trial (`runs/ephemeris_halo/20261208_042617_076/report.md`) passed with a
4.686887e-8 segment defect in 122.6 s, offering more margin for about 4.5 s of
observed elapsed time; it is the more conservative choice if a small runtime
increase is acceptable. The observed 118.1 s is about 3.2 times faster than the
374.7 s multistep four-segment run, but different settings and machine loads
make this a descriptive comparison, not a controlled benchmark. Its accepted
cost is 6.52% of the specified cap. The slower 3e-8 continuation-tolerance trial
(`runs/ephemeris_halo/20261208_040019_907/report.md`) has still more
segment-defect margin. The preceding 3e-7 run's KKT residual was 2.795714e-5,
much weaker than the multistep trial's 7.530278e-9; independently passing the
trajectory and cost gates does not establish the same least-change stationarity
accuracy. The maximum absolute difference between corresponding final
patch-state components in the 3e-7 direct and multistep runs was 3.063429e-8 in
the mixed solver-state coordinates. This is an endpoint comparison, not proof
that the intervening branch is the same. Allowing an initially noncontracting
correction and jumping directly to the target are aggressive choices: only the
initial and final points are accepted, so intermediate cost and branch behavior
are not measured. The multi-step trial above provides a more informative sampled
path.

The independent ballistic frame comparison is materially sensitive to
integration tolerance. In particular, a looser setting failed the same 1e-7
frame criterion on the same corrected solution. The successful 3e-14 absolute
and relative tolerances are close to double-precision limits; passing at that
setting is an observed numerical check, not an error bound or proof of frame
accuracy.

## Configuration and outcome

| Quantity                                           |                              Four-segment trial |
| -------------------------------------------------- | ----------------------------------------------: |
| Perigee ET/TDB, seconds past J2000                 |                             851373154.155037999 |
| Perigee TDB calendar date                          |                         2026-12-24 08:32:34.155 |
| Perigee anchor error                               |                                             0 s |
| CR3BP halo period                                  | 2.78261470554 solver time units (12.08345 days) |
| Length / time scales                               |                     384400 km / 375190.258893 s |
| Padded / retained revolutions                      |           4 / 2 (nominally 24.17 days retained) |
| Segments / revolution                              |                                               1 |
| Continuation ode113 relative / absolute tolerances |                                     1e-9 / 1e-9 |
| KKT residual / step tolerances                     |                                     1e-8 / 1e-7 |
| Initial / maximum pseudo-arclength step            |                                      0.25 / 0.5 |
| Independent ode113 relative / absolute tolerances  |                                   3e-14 / 3e-14 |
| Independent solver-unit acceptance threshold       |                                            1e-7 |
| Accepted / rejected continuation attempts          |                                           3 / 0 |
| Attempt residual evaluations                       |                                              21 |
| Maximum accepted-path weighted cost                |                                6.52056302533e-5 |
| Maximum segment state defect, infinity norm        |                                 3.834414725e-10 |
| Maximum epoch defect, solver time                  |                                 1.776356839e-15 |
| Frame cross-check, solver infinity norm            |                                 5.619709142e-10 |
| Ballistic-to-shooting maximum position deviation   |                                0.00592450419 km |
| Ballistic-to-shooting maximum velocity deviation   |                               3.52827167e-5 m/s |

The cost check evaluates every **accepted** path point after continuation; it
does not stop a run immediately if the cap is crossed. Here
`J = 0.5 * (x - x_ref)' * W * (x - x_ref)`, with weight 1 on patch states, 0 on
durations, and 1e-3 on free epochs. The ballistic deviations are diagnostics,
not acceptance criteria. Segment defects are from independently repropagating
each segment with state-only pulsating dynamics. The frame check compares a
separately integrated inertial ballistic arc with the transformed pulsating
ballistic arc. The frame gate uses a mixed state infinity norm in solver units;
the plotted position difference alone is not the gate metric. Dense-trajectory
maxima are sampled, not analytically maximized over continuous time.

The target landing includes the continuation algorithm's fixed-epsilon
corrector; no additional epsilon-one mesh or accuracy refinement was run.

The accepted continuation attempts were:

| Attempt |     Epsilon | Arclength step | Corrector iterations | Elapsed (min) |
| ------: | ----------: | -------------: | -------------------: | ------------: |
|       1 | 0.249750043 |           0.25 |                    3 |           1.7 |
|       2 | 0.749240365 |            0.5 |                    4 |           3.0 |
|       3 | 1.000000000 |          0.251 |                    7 |           6.1 |

## Visualizations

Figure, Comparison of completed passing trials:
`runs/ephemeris_halo/summary-figures/trial-comparison.png`

Vector PDF: `runs/ephemeris_halo/summary-figures/trial-comparison.pdf`. The
horizontal labels are EST run start times, mapped to full run IDs below. The
01:41 run used eight segments and 1e-12 validation tolerances; the remaining
displayed runs used four segments and 3e-14 validation tolerances. The figure
includes only completed passing runs, not the failed or interrupted experiments.
Machine load and settings differ between runs, and the cost is not
grid-independent. The KKT residual is a combined stationarity/continuity norm,
not the independent segment gate.

- Continuation path and cost
  (`runs/ephemeris_halo/20261208_015542_954/dense-figures/path.png`) (vector
  PDF: `runs/ephemeris_halo/20261208_015542_954/dense-figures/path.pdf`): the
  sampled accepted path increases monotonically in epsilon, and the cost remains
  comfortably below the limit for this trial.
- Retained geometry
  (`runs/ephemeris_halo/20261208_015542_954/dense-figures/geometry.png`) (vector
  PDF: `runs/ephemeris_halo/20261208_015542_954/dense-figures/geometry.pdf`):
  reference, corrected arcs and ballistic arc appear close on the plotted scale.
  The overlay alone does not establish accuracy.
- Independent checks and ballistic deviation
  (`runs/ephemeris_halo/20261208_015542_954/dense-figures/validation.png`)
  (vector PDF:
  `runs/ephemeris_halo/20261208_015542_954/dense-figures/validation.pdf`): the
  segment defects are below the gate; the frame and ballistic differences grow
  toward the end of the retained arc.
- MATLAB result and metadata
  (`runs/ephemeris_halo/20261208_015542_954/perigee.mat`), console
  (`runs/ephemeris_halo/20261208_015542_954/console.log`), and tolerance-study
  log (`runs/ephemeris_halo/20261208_015542_954/tolerance-study.log`).
- Fast direct-landing trial: path
  (`runs/ephemeris_halo/20261208_043244_942/path.png`), geometry
  (`runs/ephemeris_halo/20261208_043244_942/geometry.png`), validation
  (`runs/ephemeris_halo/20261208_043244_942/validation.png`), and result data
  (`runs/ephemeris_halo/20261208_043244_942/perigee.mat`).

The dense figures use 160 samples per segment; rerunning independent validation
with that denser grid passed and retained the maxima reported above. The
original run used 40 samples per segment.

## Validation tolerance sensitivity

The following revalidates the *same* four-segment corrected solution, changing
both ode113 tolerances together. Pass/fail here refers to the independent
continuity and frame checks; the accepted-path cost is unchanged.

| RelTol = AbsTol | Max segment defect | Max frame error | Frame gate | Ballistic position (km) | Ballistic velocity (m/s) |
| --------------: | -----------------: | --------------: | :--------: | ----------------------: | -----------------------: |
|           1e-12 |    8.143778785e-10 |  2.349119025e-7 |    fail    |            0.0547746843 |            3.26115688e-4 |
|           3e-13 |    3.785741330e-10 |  2.993277970e-8 |    pass    |          0.000806946442 |            4.79319066e-6 |
|           1e-13 |    3.986423447e-10 |  5.691224592e-8 |    pass    |            0.0180073082 |            1.07216326e-4 |
|           3e-14 |    3.834414725e-10 | 5.619709142e-10 |    pass    |           0.00592450419 |            3.52827167e-5 |

The variation is nonmonotonic; small ballistic differences at one tolerance
should not be interpreted as reliably resolved physical stability. A separate
eight-segment study
(`runs/ephemeris_halo/20261208_014148_490/tolerance-study.log`) also alternates
pass/fail as tolerances change.

As an additional integrator cross-check, the same retained-arc initial state was
propagated with MATLAB's `ode89` independently in pulsating and inertial
coordinates. The ballistic position deviation uses the original ode113 shooting
arcs for comparison:

| ode89 RelTol = AbsTol |     Frame error | Ballistic position (km) | Ballistic velocity (m/s) |
| --------------------: | --------------: | ----------------------: | -----------------------: |
|                 1e-12 |  5.989197249e-9 |           0.00693855547 |            4.13220847e-5 |
|                 1e-13 | 5.130404990e-10 |           0.00560288717 |            3.33679943e-5 |
|                 3e-14 | 2.024355128e-10 |           0.00578234243 |            3.44366470e-5 |

These are encouraging independent-integrator checks, not a rigorous bound; they
do not repeat the segment-continuity checks with ode89. The solver-study log
(`runs/ephemeris_halo/20261208_015542_954/solver-study.log`) and MAT data
preserve the numerical results.

For the faster direct-landing solution, ode113 frame errors at the same four
tolerances were respectively 2.182716571e-7, 2.545857059e-8, 4.464105230e-8, and
1.956835116e-8; only the first failed the 1e-7 frame gate. With ode89, the frame
errors at 1e-12, 1e-13, and 3e-14 were 5.219075827e-8, 2.704593216e-10, and
4.662049635e-10. See the direct trial's tolerance
(`runs/ephemeris_halo/20261208_030623_371/tolerance-study.log`) and solver
(`runs/ephemeris_halo/20261208_030623_371/solver-study.log`) studies. The two
solvers still use the same force model and transformations.

## Trial history

Times are actual observed elapsed times, not controlled benchmarks; the
configurations, integration tolerances and machine contention differ. Costs sum
over patch variables, so values from different segment counts are not
grid-independent measures of proximity.

| Run                                                                         | Segments | Outcome                                                                                                                                                                                                                                                                                                                                                               |
| --------------------------------------------------------------------------- | -------: | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 20261207_231952_623                                                         |       32 | Interrupted during initial work, before any completed continuation attempt; its startup-only files were selected for final cleanup.                                                                                                                                                                                                                                   |
| `runs/ephemeris_halo/20261207_232509_392/report.md`                         |       32 | Deliberately interrupted at 58.8 min; last accepted epsilon 0.049906644, then two rejected attempts.                                                                                                                                                                                                                                                                  |
| `runs/ephemeris_halo/20261208_002450_811/report.md`                         |       16 | Deliberately interrupted around 60 min; last accepted epsilon 0.609140320, ten accepted and three rejected attempts. It slowed rather than reversing direction.                                                                                                                                                                                                       |
| `runs/ephemeris_halo/20261208_011223_038/report.md`                         |        8 | Reached epsilon 1; independent checks passed at 1e-12, 743.6 s through validation; final cost 1.73365193062e-4.                                                                                                                                                                                                                                                       |
| `runs/ephemeris_halo/20261208_012836_682/report.md`                         |        8 | Interrupted by the session; last accepted epsilon 0.599519610 at 6.3 min.                                                                                                                                                                                                                                                                                             |
| `runs/ephemeris_halo/20261208_012855_061/report.md`                         |        4 | Interrupted by the session; last accepted epsilon 0.998980424 at 6.1 min.                                                                                                                                                                                                                                                                                             |
| `runs/ephemeris_halo/20261208_014148_490/report.md`                         |        8 | Reached epsilon 1 and passed the accepted-path cost and independent gates at 1e-12; 698.8 s. The tolerance study reveals a failure at 3e-13.                                                                                                                                                                                                                          |
| `runs/ephemeris_halo/20261208_014149_543/report.md`                         |        4 | Reached epsilon 1 and passed cost, but failed the 1e-7 frame gate at 1e-12; 452.8 s. Revalidation at 1e-13 and 3e-14 passed.                                                                                                                                                                                                                                          |
| `runs/ephemeris_halo/20261208_015542_954/report.md`                         |        4 | Reached epsilon 1 and passed cost and independent checks at 3e-14; 374.7 s.                                                                                                                                                                                                                                                                                           |
| `runs/ephemeris_halo/20261208_020441_594/report.md`                         |        4 | Cleared-workspace standard demo with committed defaults repeated the same result and passed all checks; 430.3 s.                                                                                                                                                                                                                                                      |
| `runs/ephemeris_halo/20261208_021302_448/report.md`                         |        4 | Initial step 0.5, maximum 1; reached epsilon 1 and passed at 3e-14 in 357.7 s, using 20 attempt residual evaluations. The second step stopped just short of 1, requiring a third landing attempt.                                                                                                                                                                     |
| `runs/ephemeris_halo/20261208_022010_685/report.md`                         |        4 | Initial step 1.1 targeted direct landing; rejected after contraction ratio 1.3867 exceeded the 0.5 limit. Adaptive fallback reached epsilon 1 and passed the gates; the rejected attempt is not evidence that a one-step solution converged.                                                                                                                          |
| `runs/ephemeris_halo/20261208_022705_259/report.md`                         |        4 | Continuation tolerances 1e-8, initial step 0.5: reached epsilon 1 and passed all gates in 281.7 s, with 20 attempt residual evaluations. Maximum segment and frame errors were 3.810471e-9 and 8.457742e-10; max cost was 6.52056288349e-5.                                                                                                                           |
| `runs/ephemeris_halo/20261208_023301_900/report.md`                         |        4 | Continuation tolerances 1e-7: the initial reference correction converged in three iterations, exceeding the existing one-iteration gate. The run failed before continuation; no epsilon-one validation was performed.                                                                                                                                                 |
| `runs/ephemeris_halo/20261208_023440_520/report.md`                         |        4 | Continuation tolerances 3e-8: reached epsilon 1 and passed all gates in 253.7 s. Maximum segment and frame errors were 1.126220e-8 and 1.911061e-8; max cost was 6.52056256432e-5. Ballistic position deviation was 0.222763 km.                                                                                                                                      |
| `runs/ephemeris_halo/20261208_023955_614/report.md`                         |        4 | Continuation tolerances 5e-8: reached epsilon 1 and passed all gates in 260.3 s; max segment defect 2.198493e-8, max cost 6.52056317377e-5. Ballistic position deviation was 1.48466 km.                                                                                                                                                                              |
| `runs/ephemeris_halo/20261208_024521_514/report.md`                         |        4 | Tolerances 3e-8 and initial step 0.6: two accepted steps and no rejections reached epsilon 1 and passed, in 264.6 s. The landing required nine total corrections and the run used 22 residual evaluations, so fewer steps did not make it faster than the preceding 0.5-step run.                                                                                     |
| 20261208_025049_943 (`runs/ephemeris_halo/20261208_025049_943/console.log`) |        4 | Tolerances 7e-8, initial step 0.6: deliberately interrupted after nearly 10 min because it was much slower than passing trials. The last accepted epsilon was 0.987385071; two landing attempts were rejected at the corrector iteration limit. No epsilon-one validation was run.                                                                                    |
| `runs/ephemeris_halo/20261208_030138_421/report.md`                         |        4 | Tolerances 1e-8, initial step 1.1 and contraction limit 1.5: accepted a direct epsilon-one landing in 217.9 s with 15 attempt residual evaluations. Cost and independent gates passed. The relaxed guard permits an initially noncontracting correction; the accepted path contains only its endpoints and cannot establish the cost or branch behavior between them. |
| `runs/ephemeris_halo/20261208_030623_371/report.md`                         |        4 | Same direct-landing settings with 3e-8 continuation tolerances: passed in 211.9 s with 17 attempt residual evaluations. Maximum cost was 6.52056287256e-5, segment defect 9.547112e-9 and frame error 1.956835e-8.                                                                                                                                                    |
| `runs/ephemeris_halo/20261208_031149_041/report.md`                         |        4 | Direct attempt at 5e-8 hit the eight-iteration limit and was rejected; adaptive fallback reached epsilon 1 and passed. The failed direct attempt means this run is slower, not a successful one-step result.                                                                                                                                                          |
| `runs/ephemeris_halo/20261208_031823_904/report.md`                         |        4 | Direct attempt at 5e-8 with a 12-iteration corrector limit did reach epsilon 1 and pass, but took about 5.1 minutes and used 14 total corrections including the landing corrector; slower than the 3e-8 direct attempt.                                                                                                                                               |
| `runs/ephemeris_halo/20261208_032648_284/report.md`                         |        4 | Cleared-workspace demo repeated the committed direct-landing configuration, including denser sampling, and passed. It reproduced the 03:06 numerical result in 253.7 s.                                                                                                                                                                                               |
| `runs/ephemeris_halo/20261208_033405_319/report.md`                         |        4 | Direct landing with KKT residual/step tolerances 3e-8/3e-7 passed in 259.7 s, using 18 residual evaluations; it did not improve on the earlier direct trial.                                                                                                                                                                                                          |
| `runs/ephemeris_halo/20261208_033950_969/report.md`                         |        4 | Direct landing with KKT residual/step tolerances 1e-7/1e-6 passed in 186.9 s, using 12 residual evaluations. Maximum cost was 6.52056285838e-5; segment and frame errors were 1.079424e-8 and 1.378140e-8.                                                                                                                                                            |
| `runs/ephemeris_halo/20261208_034416_938/report.md`                         |        4 | Direct landing with KKT residual/step tolerances 3e-7/3e-6 passed the unchanged 1e-7 independent gate in 169.4 s, with segment defect 1.086e-8 and frame error 1.614e-9.                                                                                                                                                                                              |
| `runs/ephemeris_halo/20261208_034823_677/report.md`                         |        4 | Tolerances 1e-6/1e-5 yielded the same recorded validation values as the preceding trial; no additional accuracy is implied by the looser stopping criterion.                                                                                                                                                                                                          |
| `runs/ephemeris_halo/20261208_035237_615/report.md`                         |        4 | Tolerances 3e-6/3e-5 reached epsilon 1 and passed, with five total corrections and a maximum segment defect of 1.244e-8.                                                                                                                                                                                                                                              |
| `runs/ephemeris_halo/20261208_035626_181/report.md`                         |        4 | Tolerances 1e-5/1e-4 reached epsilon 1 and passed; the recorded validation values match the preceding 3e-6/3e-5 trial.                                                                                                                                                                                                                                                |
| `runs/ephemeris_halo/20261208_040019_907/report.md`                         |        4 | Tolerances 3e-5/3e-4 reached epsilon 1 and passed in 138.5 s, but its final KKT residual was 2.794917e-5. This is a much weaker optimality/stationarity check than the tighter trials despite passing continuity and cost.                                                                                                                                            |
| `runs/ephemeris_halo/20261208_040425_399/report.md`                         |        4 | Tolerances 1e-4/1e-3 reached epsilon 1 in 110.9 s, but failed validation: maximum segment defect 1.367818e-5 exceeded 1e-7. Its ballistic position difference was 825.45 km; it must not be used as a passing result.                                                                                                                                                 |
| `runs/ephemeris_halo/20261208_040848_828/report.md`                         |        4 | Tolerances 6e-5/6e-4 also failed the independent segment gate, matching the preceding failed trial's displayed errors.                                                                                                                                                                                                                                                |
| `runs/ephemeris_halo/20261208_041401_293/report.md`                         |        4 | The cleared-workspace demo repeated the committed fastest configuration and passed, reproducing the 04:00 numerical validation values.                                                                                                                                                                                                                                |
| `runs/ephemeris_halo/20261208_041906_213/report.md`                         |        4 | Continuation tolerances 5e-8 with the fast corrector passed in 139.3 s, but had a larger segment defect (1.971065e-8) and ballistic position difference (1.33499 km) than the 04:00 trial.                                                                                                                                                                            |
| `runs/ephemeris_halo/20261208_042249_334/report.md`                         |        4 | Continuation tolerances 1e-7 with the fast corrector passed in 130.5 s; segment defect 4.604212e-8, max cost 6.52056277595e-5.                                                                                                                                                                                                                                        |
| `runs/ephemeris_halo/20261208_042617_076/report.md`                         |        4 | Continuation tolerances 2e-7 passed in 122.6 s; segment defect 4.686887e-8, frame error 3.697199e-9, max cost 6.52056084136e-5. Ballistic position difference was 3.08806 km.                                                                                                                                                                                         |
| `runs/ephemeris_halo/20261208_042933_169/report.md`                         |        4 | Continuation tolerances 5e-7 reached epsilon 1 but failed the independent segment gate: 2.840e-7 versus the 1e-7 limit.                                                                                                                                                                                                                                               |
| `runs/ephemeris_halo/20261208_043244_942/report.md`                         |        4 | Continuation tolerances 3e-7 passed in 118.6 s, but the segment defect 9.129579e-8 is close to the 1e-7 gate. Ballistic position difference was 4.27738 km.                                                                                                                                                                                                           |
| `runs/ephemeris_halo/20261208_043927_763/report.md`                         |        4 | Cleared-workspace standard demo repeated the committed 3e-7 settings, reached epsilon 1, passed all checks and reproduced the preceding trial's displayed numerical results in 118.1 s.                                                                                                                                                                               |
| `runs/ephemeris_halo/20261208_044440_451/report.md`                         |        4 | Continuation tolerances 4e-7 reached epsilon 1 but failed the independent segment gate: 1.567e-7 versus the 1e-7 limit. Its ballistic position difference was 10.6512 km.                                                                                                                                                                                             |
| `runs/ephemeris_halo/20261208_044820_437/report.md`                         |        4 | Continuation tolerances 3.2e-7 passed in 121.5 s; segment defect 8.779128e-8, frame error 4.847916e-8, maximum cost 6.52056404649e-5, and ballistic position difference 5.06802 km.                                                                                                                                                                                   |
| `runs/ephemeris_halo/20261208_045150_414/report.md`                         |        4 | Continuation tolerances 3.5e-7 reached epsilon 1 but failed the independent segment gate: 1.373e-7 versus the 1e-7 limit. Its ballistic position difference was 6.05164 km.                                                                                                                                                                                           |

For comparison, the final KKT infinity-norm residual was 9.7510e-9 in the 03:06
direct trial, 7.8465e-8 at 03:39, 7.8423e-8 at 03:44, and 9.2086e-8 at 03:52.
Relaxing a corrector threshold is not equivalent to changing only the ODE
integration tolerance: the continuity and cost gates do not independently
certify KKT optimality.

The 04:00 trial's ode113 tolerance study
(`runs/ephemeris_halo/20261208_040019_907/tolerance-study.log`) passed the frame
gate at 1e-12, 1e-13, and 3e-14 but failed at 3e-13. Its ode89 check
(`runs/ephemeris_halo/20261208_040019_907/solver-study.log`) passed at 1e-12,
1e-13, and 3e-14, with frame differences of 6.599942e-8, 2.023693e-9, and
1.976988e-9 respectively.

The preceding 3e-7 trial's ode113 tolerance study
(`runs/ephemeris_halo/20261208_043244_942/tolerance-study.log`) passed at 1e-12,
3e-13, 1e-13, and 3e-14, with segment defects between 9.1156e-8 and 9.1428e-8.
Its ode89 frame check
(`runs/ephemeris_halo/20261208_043244_942/solver-study.log`) passed at 1e-12,
1e-13, and 3e-14. A separate ode89 segment study
(`runs/ephemeris_halo/20261208_043244_942/ode89-segment-study.log`) repropagated
each segment at those same tolerances, finding maximum defects of
9.127598151e-8, 9.128131221e-8, and 9.127703819e-8 respectively; all passed the
1e-7 segment gate. The solvers still use the same force model and coordinate
transformations.

The 3.2e-7 trial's ode89 segment study
(`runs/ephemeris_halo/20261208_044820_437/ode89-segment-study.log`) also passed
at the same three tolerances, with maximum defects of 8.771597001e-8,
8.773150841e-8, and 8.772762455e-8. Its observed runtime was slower than the
3e-7 demo, while 3.5e-7 and 4e-7 failed the segment gate; no monotonic
relationship between tolerance and measured defect is assumed.

## Context and limitations

Zimovan-Spreen et al.'s
[NASA baseline-orbit work](https://ntrs.nasa.gov/citations/20230010734) uses
multiple-shooting correction to construct long-duration ephemeris-model NRHO
baselines. Nunes et al.'s
[trajectory-design study](https://ar5iv.labs.arxiv.org/html/2510.18474) uses
multiple-shooting-like continuity and proximity to CR3BP structures. These are
motivation for reporting continuity and reference displacement; neither
validates this experiment or implies that the methods and force models are
identical.

These historical results used the pre-v0.4.0 implementation; current runs use
the analytic dynamics Jacobian and the flow identity for epoch sensitivity. The
Gauss-Newton approximation remains. One lunar epoch, one seed and the tested
tolerances do not establish global convergence. The DE440 granule-edge study and
the other epochs remain for Steps 11 and 12, subject to approval.
