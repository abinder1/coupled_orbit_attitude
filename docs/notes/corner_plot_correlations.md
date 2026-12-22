# What causes the correlations in the filter demo's corner plots

`tetherFilterDemo`'s corner plots show several strong correlations between state
errors, and several places where the Monte Carlo runs disagree with the filter's
prediction. This note gives the cause of each. None of them is a fault in the
filter.

- **The strong predicted correlations** come from what the sensors can and
  cannot see, and from motion the bodies share.
- **The mismatches** have one cause. The filter assumes random process noise,
  and the demo's truth has none.

Numbers are for the last update, at 210 minutes, with the default scenario on
main after the tether-curvature fix. Body 1 is the counterweight, 2 the catch
mechanism and 3 the payload.

## How to read the plots

The ellipses in the lower triangle show the **predicted correlation**. Each cell
in the upper triangle prints the **correlation of the runs** and, below it in
parentheses, that **minus the predicted correlation**. The color shows only the
second number, so a white cell can hold a correlation of 0.95: it means that the
runs agree with the prediction, not that the errors are independent.

## How this was tested

The filter was linearized along the DE440 truth. That gives its covariance and
gains for any choice of sensors and noise, and also the error covariance that
infinitely many runs would show when the truth has no process noise. With gain
$K$, transition matrix $\\Phi$ and measurement matrix $H$, the second one is

$$ P\_\\text{actual}^- = \\Phi P\_\\text{actual}^+ \\Phi^\\mathsf{T}, \\qquad
P\_\\text{actual}^+ = (I-KH)P\_\\text{actual}^-(I-KH)^\\mathsf{T} +
KRK^\\mathsf{T}, $$

with the filter's own $K$. The first equation has no process-noise term; that is
the only difference from the filter's prediction.

Then 400 runs of the real filter checked it: 200 against the demo's DE440 truth,
and 200 against a truth made by the filter's own model with its own process
noise added. The table compares all 153 correlations at once, as the RMS
difference in units of its sampling error (Fisher's $z$). A value of 1 means
they agree.

| Truth in the runs           | Against the filter's prediction | Against the calculation without truth noise |
| --------------------------- | ------------------------------- | ------------------------------------------- |
| DE440, as in the demo       | 4.33                            | **1.03**                                    |
| Filter's model, noise added | **1.04**                        | 4.04                                        |

## Strong correlations the filter predicts

| Pair                                      | Predicted        | Cause                              | Test                                        |
| ----------------------------------------- | ---------------- | ---------------------------------- | ------------------------------------------- |
| $v_x$, $v_z$ of each body                 | -0.96            | DSN range rate                     | -0.01 without that sensor                   |
| $p\_{1y}$, $p\_{2y}$ with $p\_{3y}$       | 0.84, 0.90       | Crosslink range                    | 0.20, 0.21 without it                       |
| $v\_{1y}$, $v\_{2y}$ with $v\_{3y}$       | 0.90, 0.96       | Crosslink range rate               | 0.05, 0.05 without it                       |
| $v_1$ with $v_2$, same axis               | 0.89, 0.93, 0.95 | Common process noise               | -0.79, -0.91, -0.91 without that noise      |
| $p_1$ with $p_2$, same axis               | 0.83, 0.95, 0.81 | Shared error of the center of mass | No single sensor or noise source; see below |
| Payload minus catch, $r\_{e1}$, $r\_{e2}$ | 0.95             | Crosslink range                    | -0.39 without it                            |

**Velocity x against z.** DSN range rate measures the velocity along the line
from the Earth-Moon barycenter to 1 mm/s. Across that line the filter predicts
16 to 22 mm/s. The well-known direction is within $0.3^\\circ$ of the line,
which at this point of the halo is tilted, $(0.99, 0.01, 0.15)$. What is left
lies across the tilted line, so an error in $v_z$ comes with an opposite error
in $v_x$. A quarter period later on the halo the line is nearly level, $(0.99,
0.14, 0.04)$, and the correlation drops to about -0.33.

**Payload with the tether ends.** The crosslink measures the distance between
the payload and the catch mechanism to 1 m, much better than any sensor measures
either position. At 210 minutes the line between them is mostly along y,
$(-0.39, -0.92, 0.00)$. The two may both be wrong in y, but only by the same
amount. The crosslink range rate does the same for velocity.

**The tether ends' positions.** The error of the center of mass is 4.4 to 6.3 m.
The error of one end about it is half that of the tether vector: 0.3 to 2.1 m.
Both ends therefore share most of their error. The tether vector is known well
for several reasons at once: the crosslinks, the star tracker, and a tether
model with little process noise, which lets the filter add up information over
all updates. Removing the crosslinks, the onboard angles and the camera's
angular size together still leaves 0.67, 0.90 and 0.60. Without GNSS, the main
source of absolute position, the correlations rise to 1.00.

**The tether ends' velocities.** The common process noise pushes both ends
equally, and is over 100 times stronger than the noise on the tether itself.

**Payload minus catch mechanism.** The crosslink pins one direction, which in
the plot's tether axes is $(-0.70, 0.72, 0.00)$, almost halfway between the
first two axes. The error left over is across it, so the two components are
equal.

## Mismatches between the runs and the prediction

The demo's truth follows the ephemeris without random process noise. The filter
assumes such noise, sized to cover the attraction it leaves out, mainly the
Sun's tide. That attraction is the same in every run, so it shifts the average
error and leaves the scatter unchanged. The scatter then has the correlations of
measurement noise alone. The largest ones, with the 100-run plot that raised the
question and the 200 new runs:

| Pair                 | Predicted | Calculated without truth noise | 200 runs | Mismatch in the original plot | Mismatch calculated |
| -------------------- | --------- | ------------------------------ | -------- | ----------------------------- | ------------------- |
| $p\_{3z}$, $v\_{3z}$ | 0.20      | 0.58                           | 0.60     | +0.46                         | +0.38               |
| $v\_{1z}$, $v\_{2x}$ | -0.92     | -0.46                          | -0.51    | +0.44                         | +0.45               |
| $v\_{1x}$, $v\_{2x}$ | 0.89      | 0.42                           | 0.33     | -0.43                         | -0.47               |
| $p\_{1z}$, $v\_{2z}$ | 0.17      | 0.53                           | 0.57     | +0.43                         | +0.36               |
| $p\_{2z}$, $v\_{1z}$ | 0.16      | 0.51                           | 0.48     | +0.43                         | +0.36               |
| $v\_{1y}$, $v\_{3y}$ | 0.90      | 0.51                           | 0.55     | -0.39                         | -0.40               |

The velocity pairs of the relative plot behave the same way: $v\_{e1}$ with
$v\_{e2}$ goes from 0.40 to -0.40, and $v\_{e1}$ with $v\_{e3}$ from 0.67 to
0.18. With 100 runs, a small correlation has a sampling error of about 0.1,
which covers the remaining differences.

The same cause makes the velocity histograms on the diagonal narrow: the scatter
is 0.3 to 0.4 of the predicted sigma. That does not mean the predicted sigma is
three times too large, because the steady error uses part of it:

| At 210 minutes, relative to the predicted sigma | $v_x$        | $v_y$        | $v_z$        |
| ----------------------------------------------- | ------------ | ------------ | ------------ |
| Scatter of the runs                             | 0.38 to 0.43 | 0.36 to 0.39 | 0.29 to 0.34 |
| Average error                                   | about 0.1    | about -0.6   | about -0.1   |
| Total RMS error                                 | 0.39 to 0.44 | 0.72         | 0.30 to 0.34 |

At 240 minutes, after 30 minutes without a measurement, the average error in x
and y is 0.8 to 1.0 of the predicted sigma, and the total RMS error 0.84 to
1.00. The noise level is therefore right for x and y there, and cautious for z.

## Other geometries

The calculation was repeated with the tether turned by $60^\\circ$ at the start,
and a quarter period later on the halo. The causes stay the same and the sizes
follow the geometry. With the turned tether, for example, $v\_{1x}$ with
$v\_{2x}$ goes from 0.85 to 0.18 when the truth has no noise. Starting 6.9 days
later changes no listed value by more than 0.01, because the scenario starts
from the same halo state and tether direction.

## Limits

- The calculation is linear about the truth. The 400 runs check that this is
  accurate enough at the default start; the other geometries were not checked
  with runs.
- The scripts are not in the repository. The equations above and the filter's
  own functions are enough to rebuild them.
