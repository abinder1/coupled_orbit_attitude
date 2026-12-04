# Pulsating-frame tether and filter: implementation plan

## Goal and design choice

Propagate ephemeris truth and the CR3BP filter in the same instantaneous
Earth--Moon pulsating rotating coordinates. Compute the tether correction
directly in those coordinates while preserving its dimensional reference
length, length rate, spring-damper law, and initial inertial spin.

The approach below is the simplest **identified** way to satisfy these
constraints without converting the complete tether dynamics back and forth
at every evaluation: compute the physical length and length rate, evaluate
the existing physical radial law, convert its target acceleration, and
apply a central correction. It avoids deriving a changing pulsating reference
and its derivatives. This is not a proof that no other implementation can be
equally simple.

The existing spring-damper helper assumes a constant-rate reference and
constant gains in its own coordinates; a fixed pulsating reference would
instead vary in physical length. Reuse its central-correction and Jacobian
patterns where appropriate, but do not assume it directly implements this
time-varying law.

Steps 1--9 are implemented; the ephemeris demo defaults to pulsating truth
and filter propagation, with fixed-scale reporting.
CR3BP remains an approximation even when it shares coordinates with ephemeris
truth. The pulsating path uses the effective noise calibration described in
Step 7; the selectable fixed-scale path retains its previous noise settings.

## Step 1: Establish frame quantities and time conventions

Use elapsed physical time $t$ in seconds and the corresponding absolute
ephemeris time ET. Obtain Moon-relative inertial position $R$, velocity $V$,
and acceleration $A$ from the prepared ephemeris. Define the separation
$L$, its derivatives, the DE440 mass ratio $\mu$, and the instantaneous
Kepler rate $n$ by

$$
\begin{aligned}
L &= \|R\|, &
\dot L &= \frac{R^\mathsf{T}V}{L}, &
\ddot L &= \frac{V^\mathsf{T}V+R^\mathsf{T}A-\dot L^2}{L}, \\
GM &= GM_E+GM_M, &
\mu &= \frac{GM_M}{GM}, &
n &= \sqrt{\frac{GM}{L^3}}, \qquad
\dot n=-\frac{3}{2}n\frac{\dot L}{L}.
\end{aligned}
$$

Here $L$ is in km, $n$ in inverse seconds, and dots denote physical-time
derivatives. Introduce dimensionless time $\lambda$ and the state velocity
$u$ through

$$
\frac{d\lambda}{dt}=n,\qquad
u=\frac{d\rho}{d\lambda}.
$$

Primes below denote derivatives with respect to $\lambda$. The rate $n$
is a scaling choice, not necessarily the actual angular velocity of the
ephemeris frame. Keep the solver in physical time or the existing fixed
scaled time $\tau=t/T_*$; there is no need to integrate or invert
$\lambda(t)$. Convert scaled ephemeris inputs and their derivatives
consistently.

**Check:** Test $L$, $\dot L$, $\ddot L$, and $\dot n$ against independent
derivatives for a synthetic, varying-separation ephemeris.

## Step 2: Implement the state and acceleration maps

For each body, let $r$ be EMB-centered position resolved in the rotating
axes, $v=\dot r$ its rotating-coordinate velocity, and $\rho$ its pulsating
position. Implement both directions of

$$
r=L\rho,\qquad v=\dot L\rho+Ln u,
\qquad
\rho=\frac{r}{L},\qquad
u=\frac{v-\dot L\rho}{Ln}.
$$

For $a_r=\ddot r$ and $a_\lambda=\rho''$, use

$$
a_r=\ddot L\rho+(2\dot L n+L\dot n)u+Ln^2a_\lambda,
\qquad
a_\lambda=\frac{a_r-\ddot L\rho-(2\dot L n+L\dot n)u}{Ln^2}.
$$

The three-body state retains the repository's positions-then-velocities order:

$$
x=[\rho_1;\rho_2;\rho_3;u_1;u_2;u_3],\qquad
\dot x=[nu_1;nu_2;nu_3;na_{\lambda,1};na_{\lambda,2};na_{\lambda,3}].
$$

If integrating in $\tau=t/T_*$, multiply the physical-time right-hand side
by $T_*$. The rotating velocity and acceleration are coordinate derivatives,
not inertial components merely resolved in rotating axes.

**Check:** Verify state and acceleration round trips and finite-difference
the maps with nonzero $\dot L$ and $\ddot L$.

## Step 3: Implement free-body truth and filter accelerations

For ephemeris truth, use `emframe.pulsatingRotatingDerivative`. With its
prepared fixed-scaled parameters, supply
$[\rho;d\rho/d\tau]=[\rho;T_*nu]$. If its returned lower block is
$d^2\rho/d\tau^2$, convert it to the desired acceleration:

$$
\ddot\rho=\frac{1}{T_*^2}\frac{d^2\rho}{d\tau^2},
\qquad
a_{\lambda,\mathrm{eph}}=\frac{\ddot\rho-\dot n\,u}{n^2}.
$$

For the filter, evaluate the existing CR3BP acceleration and its Jacobians
at the same pulsating state and DE440 mass ratio:

$$
a_{\lambda,\mathrm{CR3BP}}=f_{\mathrm{CR3BP}}(\rho,u;\mu).
$$

Evaluate Jacobians at fixed time: $L$, $n$, and frame quantities are known
inputs, not estimated states. The actual ephemeris-frame angular velocity
need not equal $n$; this remains a model difference.

**Check:** Compare the ephemeris pulsating acceleration against the
independently transformed public rotating derivative. Check CR3BP Jacobians
at fixed time and recover the usual CR3BP in a circular, constant-scale
case.

## Step 4: Compute the tether's physical radial target

Bodies 1 and 2 are the tether endpoints. At each RHS evaluation, define

$$
d=\rho_2-\rho_1,\qquad
w=u_2-u_1,\qquad
\ell=\|d\|,\qquad e=\frac{d}{\ell},\qquad
\ell'=e^\mathsf{T}w.
$$

Reject coincident endpoints explicitly. Compute physical separation $D$
and its physical rate directly, including the scale-rate contribution:

$$
D=L\ell,\qquad \dot D=\dot L\ell+Ln\ell'.
$$

Let $D_{\mathrm{ref}}$ and $\dot D_{\mathrm{ref}}$ be the dimensional
reference and its rate. Preserve the existing radial spring-damper law:

$$
\ddot D_{\mathrm{des}}=
\ddot D_{\mathrm{ref}}
-k(D-D_{\mathrm{ref}})-c(\dot D-\dot D_{\mathrm{ref}}).
$$

The current reference is 200 km at zero rate; for the existing constant-rate
reference, $\ddot D_{\mathrm{ref}}=0$. Preserve the current physical gains:
if $k_*$ and $c_*$ are the existing fixed-scaled gains, then
$k=k_*/T_*^2$ and $c=c_*/T_*$. A nonzero reference rate in the existing
fixed scaling converts to physical units using $L_*/T_*$.

**Check:** For varying $L$, verify that a constant physical reference is
not treated as a constant pulsating length. Test nonzero physical length
and reference rates as well as the current zero-rate case.

## Step 5: Apply the tether correction in pulsating coordinates

Convert the physical radial target from Step 4 into a pulsating target:

$$
\ell''_{\mathrm{des}}=
\frac{\ddot D_{\mathrm{des}}-\ddot L\ell
      -(2\dot L n+L\dot n)\ell'}{Ln^2}.
$$

Given the free-body pulsating accelerations $a_1^0$ and $a_2^0$ from
Step 3, compute the geometric term and relative correction:

$$
b=\frac{\|w\|^2-(\ell')^2}{\ell},\qquad
T=e^\mathsf{T}(a_2^0-a_1^0)+b-\ell''_{\mathrm{des}}.
$$

Apply the central correction using the same mass fraction as the existing
model; body 3 remains free:

$$
\eta=\frac{m_2}{m_1+m_2},\qquad
a_1=a_1^0+\eta Te,\qquad
a_2=a_2^0-(1-\eta)Te,\qquad
a_3=a_3^0.
$$

Here $T$ is a relative acceleration in $\lambda$ units, not a force.
As in the existing model, do not clip it to a pulling-only tether. Compute
fixed-time position and velocity Jacobians for covariance propagation,
including dependence on both free-body accelerations and the target.

**Check:** Recover $\ddot D_{\mathrm{des}}$ from the resulting accelerations
and verify that the mass-weighted correction cancels. Independently compare
against the existing dimensional-equivalent rotating-frame tether model for
the same physical states and forces. Test off-reference states, varying
frame scales, payload independence, and finite-difference Jacobians.

## Step 6: Initialize and propagate the truth

Construct the initial physical rotating state using the existing scenario
conventions, then apply Step 2. Preserve the existing initial inertial spin
of one revolution per 55 minutes; it is an initial condition, not a
prescribed spin history. Let $\omega$ be the actual rotating-frame angular
velocity and $C$ rotate rotating-frame components to inertial components.
For relative position $s=Ld$, verify the converted initial state using

$$
\dot s_{\mathrm{inertial}}=C\bigl(\dot s+\omega\times s\bigr),
\qquad
\dot s=\dot Ld+Ln w.
$$

Check the physical reference length and rate at the initial epoch. Continue
the tether-forward, payload-backward rendezvous initialization at the actual
absolute scenario times, within the prepared ephemeris window. Reject
incomplete integrations.

**Check:** Verify the dimensional initial relative inertial velocity and
55-minute spin for the chosen tether direction. Compare the transformed
ephemeris trajectory against the existing fixed-scale rotating propagation
with the same physical setup and numerical tolerances.

## Step 7: Transform the initial covariance and propagate the EKF

At fixed time, the one-body map from pulsating to dimensional rotating state is

$$
J=\begin{bmatrix}LI_3&0\\ \dot L I_3&LnI_3\end{bmatrix},
\qquad P_{\mathrm{rot}}=JP_{\mathrm{puls}}J^\mathsf{T}.
$$

Build $J_{18}$ in positions-then-velocities ordering. Transform the
initial covariance and its sampling factor with the inverse map at the
initial epoch; retain the position-velocity cross terms. For physical-time
propagation use the Jacobian $F_t$ of the **complete** Step 2--5 RHS:

$$
\dot P=F_tP+PF_t^\mathsf{T}+W_t.
$$

Retain the existing radial, transverse, and payload process-noise channel
shapes, and add an independent isotropic acceleration channel common to both
tether endpoints. One direct conversion avoids ambiguity about white-noise
time scaling. Let
$S=\operatorname{diag}(L_*I_9,(L_*/T_*)I_9)$,
$J_*=S^{-1}J_{18}$, and $W_*$ be the existing fixed-scale process-noise
covariance contribution per unit $\tau$, evaluated at the equivalent state.
Then use

$$
W_t=\frac{1}{T_*}J_*^{-1}W_*J_*^{-\mathsf{T}}.
$$

Equivalently, a fixed-scale acceleration PSD $q_*$ corresponds to
$q_{\mathrm{phys}}=(L_*^2/T_*^3)q_*$ in consistent physical units;
physical acceleration noise enters $\dot u$ with scale $1/(Ln)$.
If the solver uses $\tau$, multiply the **whole** physical-time covariance
derivative by $T_*$. Do not treat the three old numerical PSD values as
unchanged pulsating-coordinate PSDs.

**Check:** Finite-difference the complete RHS at fixed time; compare
covariance and process-noise transformations in both directions, including
cross terms and nonzero scale rate. Verify a matched-model filter case.

### Effective white-noise calibration

The pulsating example's `calibratedProcessNoise` uses the configured four-hour
DE440 free-body mismatch diagnostic, sampled every 30 seconds. Project the
body-2-minus-body-1 mismatch onto the tether and its transverse plane; use
time-weighted RMS values of the radial component and each transverse axis.
Use per-axis RMS values for the payload and tether center-of-mass mismatches.
For a 3300 s averaging interval, take $q=\sigma_a^2(3300\,\mathrm{s})$.
For the relative channels, divide the relative-acceleration PSD by
$(1/(1-\eta)+1/\eta)^2$ to account for the existing force-noise shapes.

For the default case with $\eta=0.5$, the resulting physical PSDs in
$\mathrm{m^2/s^3}$ are approximately $5.05\times10^{-7}$ radial,
$4.24\times10^{-10}$ transverse, $2.99\times10^{-6}$ payload, and
$1.22\times10^{-6}$ common-mode. These are then converted to fixed-scaled
solver units. They are calibrated for this scenario, not automatically
recalibrated when the trajectory, mass fraction, or averaging interval changes.
The common and payload channels are independent and isotropic. This is an
effective uncertainty assumption: white noise does not reproduce the observed
persistent bias, correlation, or time history. The diagnostic compares
free-body accelerations; tether forces can change the realized mismatch.

## Step 8: Adapt measurements, errors, and reporting

At each measurement epoch, map both truth and filter predictions to the
existing fixed-scale rotating state before invoking the measurement models.
With $J_*$ from Step 7, use

$$
y=J_*x,\qquad h_{\mathrm{puls}}(x)=h(y),\qquad
H_x=H_yJ_*.
$$

Keep measurement covariances in the units expected by $h$. In particular,
do not scale range rates by separation alone: the velocity map includes
$\dot L\rho$. Transform full error covariance matrices for dimensional
plots and uncertainties. Compute NEES using mutually consistent states and
covariances.

**Check:** Compare measurement values and finite-difference Jacobians
against equivalent rotating states, including range rates. Check dimensional
velocity uncertainty and NEES invariance under the coordinate map.

## Step 9: Validate and document the complete comparison

1. Use synthetic ephemerides for unit tests, including a circular
   constant-scale case and a varying-separation case. Preserve the existing
   CR3BP-only scenario and its ability to run without DE440; use a matched
   model to test filter behavior independently of model mismatch.
2. Run the ephemeris and CR3BP truth comparisons with the same physical
   scenario, random seed, measurement schedule, and process-noise
   assumptions. Report per-update NEES/ANEES and free-body acceleration
   mismatch; do not presume the pulsating representation improves consistency.
3. Use a separately matched 24-hour configuration when comparing against the
   earlier one-day results; do not silently change the current configuration.
4. Update demo help, frame contracts, derivations, and setup instructions to
   distinguish fixed solver time, Kepler-scaled time, and dimensional tether
   prescriptions. Preserve the existing diagnostic and fixed-scale mode.

DE440 is required only for the physical end-to-end checks; the checks above
do not establish that the filter is statistically consistent.

### Four-hour comparison

The matched assessment uses 100 paired trials, seed 1, all eight measurement
groups, six updates, the DE440 mass ratio, and the same calibrated physical
process-noise channels. The two ephemeris cases share the ephemeris-anchored
initial state; the CR3BP control uses the same initial physical state after
correcting for the initial frame-rate difference, and need not rendezvous.
The fixed-scale and pulsating filters are different CR3BP approximations, so
their difference cannot be attributed to coordinates alone. At the six update
times, independently propagated ephemeris truths agree to within 0.45 mm in
each position component and 0.97 mm in tether separation.

Whole-state ANEES (18 degrees of freedom):

| Time (min) | Ephemeris / pulsating | Ephemeris / fixed | CR3BP / CR3BP |
|---:|---:|---:|---:|
| 35  | 17.65 | 18.37 | 17.66 |
| 70  | 14.83 | 230.94 | 14.42 |
| 105 | 15.01 | 88.98 | 14.77 |
| 140 | 14.11 | 108.43 | 13.52 |
| 175 | 14.92 | 104.31 | 14.18 |
| 210 | 16.08 | 107.88 | 15.01 |

The nominal 95% mean chi-square bounds are [16.84, 19.19]. Truth does not
sample the process noise assumed by either filter, and the dynamics and
measurements are nonlinear; these bounds are therefore diagnostic, not proof
of consistency. In particular, both the pulsating case and matched-model
control fall below the nominal lower bound after the first update. In this
scenario, the fixed-scale case rises well above the upper bound after the first
update. These results do not validate or compare the earlier 24-hour case.

Along the shared ephemeris trajectory, the RMS/peak magnitude of the
free-body acceleration mismatch between ephemeris and pulsating CR3BP,
including frame-motion terms, is respectively $4.20/5.77$, $4.09/5.76$,
$5.21/5.21$, $3.33/3.36$, and $4.95/4.98$, all times $10^{-5}$
$\mathrm{m/s^2}$, for body 1, body 2, payload, tether center of mass, and
body-2-minus-body-1. The reusable comparison script reports per-update
individual NEES ranges and all body-block ANEES and saves all per-run NEES.
