# Mathematics of the pulsating-frame tether filter

This document derives the mathematics used by the ephemeris-truth, CR3BP
filter in [`tetherFilterDemo.m`](../examples/tetherFilterDemo.m). It follows
the calculation from ephemeris preparation through propagation, measurements,
and reporting. Equations are grouped by mathematical dependency, with links
to the corresponding implementation.

The filter is a **model** of the truth, not a coordinate transformation of
the ephemeris equations into CR3BP. Both are expressed in the same pulsating
coordinates, but the filter assumes circular CR3BP accelerations while truth
uses the ephemeris force model and the actual moving frame.

## 1. Notation and state

Physical time $t$ is elapsed seconds from the scenario's initial ephemeris
epoch, so $\mathrm{ET}=\mathrm{ET}_0+t$. A dot denotes $d/dt$ in physical
units unless a different differentiation variable is explicitly stated.
The fixed length and time scales are $L_*$ and $T_*$. The actual solver uses

$$
\tau=\frac{t}{T_*},\qquad \frac{d}{d\tau}=T_*\frac{d}{dt}.
$$

Let $\lambda$ be the Kepler-scaled time defined below; a prime denotes
$d/d\lambda$. No integration or inversion of $\lambda(t)$ is needed. The
three-body filter state is

$$
x=\begin{bmatrix}\rho_1\\\rho_2\\\rho_3\\u_1\\u_2\\u_3\end{bmatrix},
\qquad u_i=\rho_i', \qquad x\in\mathbb R^{18}.
$$

Here body 1 is the counterweight, body 2 the catch mechanism, and body 3
the payload. Each block is a three-vector; positions come before velocities.
The $u_i$ are derivatives per unit $\lambda$, **not** per second or per
solver time. Write $[a]_\times b=a\times b$ and $I_m$ for the $m$-identity.
The Earth--Moon mass fraction $\mu$ and tether mass fraction $\eta$ are
different quantities.

The relevant code is organized as follows:

| Calculation | Implementation |
|---|---|
| Frame scales and coordinate maps | [`+coa/+frame`](../toolbox/+coa/+frame/) |
| Ephemeris and CR3BP free-body accelerations | [`ephemerisPulsatingAcceleration`](../toolbox/+coa/+orbit/ephemerisPulsatingAcceleration.m), [`cr3bp`](../toolbox/+coa/+orbit/cr3bp.m) |
| Tether target, correction, and Jacobians | [`pulsatingTetherRadialTarget`](../toolbox/+coa/+orbit/pulsatingTetherRadialTarget.m), [`pulsatingTetherAccel`](../toolbox/+coa/+orbit/pulsatingTetherAccel.m) |
| State and covariance propagation | [`pulsatingTetheredThreeBodyRhs`](../toolbox/+coa/+orbit/pulsatingTetheredThreeBodyRhs.m), [`pulsatingTetheredThreeBodyEkfPropagation`](../toolbox/+coa/+orbit/pulsatingTetheredThreeBodyEkfPropagation.m) |
| Initialization and frame-dependent routing | [`Scenario`](../examples/+tetherFilterDemoSupport/Scenario.m), [`PulsatingScenario`](../examples/+tetherFilterDemoSupport/PulsatingScenario.m) |
| Measurement adapter and update | [`pulsatingMeasurementModels`](../toolbox/+coa/+meas/pulsatingMeasurementModels.m), [`measurementModels`](../toolbox/+coa/+meas/measurementModels.m), [`ekfUpdate`](../toolbox/+coa/+filter/ekfUpdate.m) |
| Reporting and consistency | [`Coordinates`](../examples/+tetherFilterDemoSupport/Coordinates.m), [`MonteCarlo`](../examples/+tetherFilterDemoSupport/MonteCarlo.m) |

## 2. Earth--Moon frame and pulsation

### 2.1 Ephemeris axes

Let $R$, $V=\dot R$, $A=\dot V$, and $J=\dot A$ be the Moon's inertial
position, velocity, acceleration, and jerk **relative to Earth**. Define

$$
L=\|R\|,\quad H=R\times V,\quad h=\|H\|,\quad
\hat x=\frac{R}{L},\quad \hat z=\frac{H}{h},\quad
\hat y=\hat z\times\hat x,\quad C=[\,\hat x\ \hat y\ \hat z\,].
$$

$C$ maps rotating-frame components to inertial components. The axes are
undefined if the Earth--Moon line or orbital-plane normal is degenerate.
The origin is the Earth--Moon barycenter (EMB). The separation and its
physical-time derivatives are

$$
\dot L=\frac{R^{\mathsf T}V}{L},\qquad
\ddot L=\frac{V^{\mathsf T}V+R^{\mathsf T}A-\dot L^2}{L}.
$$

The rotating-frame angular velocity $\omega$ is defined by
$\dot C=C[\omega]_\times$. With $A_R=C^{\mathsf T}A$ and
$J_R=C^{\mathsf T}J$, its components and their derivatives are

$$
\begin{aligned}
\omega_x&=\frac{L(A_R)_z}{h},&
\omega_y&=0,&
\omega_z&=\frac{h}{L^2},\\
\dot\omega_x&=\frac{\dot L(A_R)_z+
L\big((J_R)_z-\omega_x(A_R)_y\big)}{h}
-\frac{L^2(A_R)_y(A_R)_z}{h^2},&
\dot\omega_y&=0,&
\dot\omega_z&=\frac{(A_R)_y}{L}-2\frac{\dot L}{L}\omega_z.
\end{aligned}
$$

The actual angular velocity can have an $x$ component because the orbital
plane moves. These expressions match
[`earthMoonFrameKinematics`](../external/ephem_integrator/toolbox/+emframe/+orbit/earthMoonFrameKinematics.m).

### 2.2 The Kepler time scale

Let $GM_E$ and $GM_M$ be the prepared Earth and Moon gravitational
parameters. The mass ratio and instantaneous Kepler rate are

$$
\mu=\frac{GM_M}{GM_E+GM_M},\qquad
n=\sqrt{\frac{GM_E+GM_M}{L^3}},\qquad
\dot n=-\frac32 n\frac{\dot L}{L},\qquad
\frac{d\lambda}{dt}=n>0.
$$

$n$ is a scalar choice of **time scale**. It is not, in general, the
ephemeris-frame angular velocity or even $\omega_z$. For example, noncircular
Earth--Moon motion changes $\omega_z/n$, and plane motion can make
$\omega_x\ne0$. The distinction is essential in both the truth dynamics and
the interpretation of CR3BP. See
[`pulsatingFrameScales`](../toolbox/+coa/+frame/pulsatingFrameScales.m).

### 2.3 Physical and solver-scaled frame quantities

The helpers can use any single consistent length/time system. The example
uses fixed-scaled solver units, denoted here by a bar:

$$
\begin{gathered}
\bar L=\frac{L}{L_*},\quad
\bar L_\tau=\frac{T_*}{L_*}\dot L,\quad
\bar L_{\tau\tau}=\frac{T_*^2}{L_*}\ddot L,\\
\bar n=T_*n=\frac{d\lambda}{d\tau},\qquad
\bar n_\tau=T_*^2\dot n,\qquad
\overline{GM}=\frac{T_*^2}{L_*^3}GM.
\end{gathered}
$$

Thus $\bar n=\sqrt{\overline{GM}/\bar L^3}$ and
$\bar n_\tau=-(3/2)\bar n\bar L_\tau/\bar L$. In the code these five
quantities are `frame.separation`, `separation_rate`, `separation_accel`,
`rate`, and `rate_dot`. The ephemeris and force parameters must be prepared
in the same units; the demo uses
[`prepareScaledDynamics`](../external/ephem_integrator/toolbox/+emframe/prepareScaledDynamics.m).
In particular, `rate` is $\bar n$, not physical $n$, in this path.
For example, the relative ephemeris inputs in solver units are

$$
\bar R=\frac R{L_*},\qquad
\bar V=\frac{T_*V}{L_*},\qquad
\bar A=\frac{T_*^2A}{L_*},\qquad
\bar J=\frac{T_*^3J}{L_*}.
$$

## 3. Coordinate, velocity, and acceleration maps

For one body let $r$ be its dimensional EMB-centered position resolved in
the rotating axes, and let $v=\dot r$ be the derivative of those rotating
components. Define the pulsating position $\rho$ and velocity $u$ by

$$
r=L\rho,\qquad
v=\dot L\rho+Ln u,\qquad
\rho=\frac rL,\qquad
u=\frac{v-\dot L\rho}{Ln}.
$$

These are rotating **coordinate derivatives**. For the relative inertial
position and velocity,

$$
r_I=Cr,\qquad v_I=C(v+\omega\times r).
$$

If absolute inertial coordinates are wanted, add the EMB position and
velocity. The $\dot L\rho$ term in $v$ is required; simply multiplying $u$
by $Ln$ is incorrect when the separation changes.

Differentiating $r=L\rho$ twice gives, with
$a_r=\ddot r$ and $a_\lambda=\rho''$,

$$
\begin{aligned}
a_r&=\ddot L\rho+(2\dot L n+L\dot n)u+Ln^2a_\lambda,\\
a_\lambda&=\frac{a_r-\ddot L\rho-(2\dot L n+L\dot n)u}{Ln^2}.
\end{aligned}
$$

These are the equations in
[`rotatingToPulsatingState`](../toolbox/+coa/+frame/rotatingToPulsatingState.m),
[`pulsatingToRotatingState`](../toolbox/+coa/+frame/pulsatingToRotatingState.m),
[`rotatingToPulsatingAcceleration`](../toolbox/+coa/+frame/rotatingToPulsatingAcceleration.m),
and [`pulsatingToRotatingAcceleration`](../toolbox/+coa/+frame/pulsatingToRotatingAcceleration.m).
They do **not** themselves supply Coriolis, centrifugal, or Euler terms:
$a_r$ already denotes the second derivative of the rotating coordinates.

For the complete state, put
$y=[\bar r_1;\bar r_2;\bar r_3;\bar v_1;\bar v_2;\bar v_3]$, where
$\bar r_i=r_i/L_*$ and $\bar v_i=T_*v_i/L_*$. At a fixed epoch,

$$
y=J_*x,\qquad
J_*=\begin{bmatrix}
\bar L I_9&0\\
\bar L_\tau I_9&\bar L\bar n I_9
\end{bmatrix},\qquad
J_*^{-1}=\begin{bmatrix}
\bar L^{-1}I_9&0\\
-\dfrac{\bar L_\tau}{\bar L^2\bar n}I_9&
\dfrac{1}{\bar L\bar n}I_9
\end{bmatrix}.
$$

[`pulsatingThreeBodyJacobian`](../toolbox/+coa/+frame/pulsatingThreeBodyJacobian.m)
constructs this map. In dimensional units replace the blocks $\bar L$,
$\bar L_\tau$, and $\bar L\bar n$ by $L$, $\dot L$, and $Ln$.

## 4. Free-body acceleration models

### 4.1 Ephemeris truth

The ephemeris model first forms the spacecraft's acceleration relative to
the EMB in inertial axes, $a_{\mathrm{rel},I}=a_{\mathrm{sc},I}-a_{\mathrm{EMB},I}$.
For completeness, its configured Newtonian spacecraft acceleration is

$$
a_{\mathrm N}=\sum_{j\in\mathcal B}
GM_j\frac{r_{j,I}-r_{\mathrm{sc},I}}
{\|r_{j,I}-r_{\mathrm{sc},I}\|^3},
$$

where $\mathcal B$ contains the 11 selected attractors. The enabled solar
Schwarzschild test-particle correction is

$$
a_{\mathrm{1PN}}=
\frac{GM_\odot}{c^2R_\odot^3}
\left[\left(\frac{4GM_\odot}{R_\odot}-v_\odot^{\mathsf T}v_\odot\right)r_\odot
+4(r_\odot^{\mathsf T}v_\odot)v_\odot\right].
$$

Here $r_\odot$ and $v_\odot$ are spacecraft position and velocity relative
to the Sun; $R_\odot=\|r_\odot\|$, and $c$ is the speed of light.
$a_{\mathrm{sc},I}=a_{\mathrm N}+a_{\mathrm{1PN}}$, while
$a_{\mathrm{EMB},I}$ comes from the prepared ephemeris. These expressions
describe the implemented force model, not an arbitrary higher-fidelity
ephemeris force model. See
[`gravityAcceleration`](../external/ephem_integrator/toolbox/+emframe/+internal/gravityAcceleration.m)
and [`embSpacecraftAcceleration`](../external/ephem_integrator/toolbox/+emframe/+internal/embSpacecraftAcceleration.m).

For $r=L\rho$ and $v=\dot L\rho+Ln u$, the rotating-coordinate acceleration is

$$
a_{r,\mathrm{eph}}=C^{\mathsf T}a_{\mathrm{rel},I}
-2\omega\times v-\dot\omega\times r-\omega\times(\omega\times r).
$$

Substitute it into the acceleration map in Section 3 to obtain
$a_{\lambda,\mathrm{eph}}$. In the actual adapter, the public ephemeris
routine instead takes $[\rho;d\rho/d\tau]=[\rho;\bar n u]$ and returns
$g_\tau=d^2\rho/d\tau^2$. The equivalent conversion is

$$
g_\tau=\bar n_\tau u+\bar n^2a_{\lambda,\mathrm{eph}},\qquad
a_{\lambda,\mathrm{eph}}=\frac{g_\tau-\bar n_\tau u}{\bar n^2}.
$$

This is the distinction between the public `emframe` pulsating velocity
and this filter's $u$. Truth propagation uses
[`ephemerisPulsatingAcceleration`](../toolbox/+coa/+orbit/ephemerisPulsatingAcceleration.m);
the demo does not use this function to compute the filter Jacobian.

### 4.2 CR3BP filter

For $\rho=[x,y,z]^{\mathsf T}$ and $u=[u_x,u_y,u_z]^{\mathsf T}$, define

$$
\begin{gathered}
e_x=[1,0,0]^{\mathsf T},\quad e_z=[0,0,1]^{\mathsf T},\quad
\Omega=[e_z]_\times,\\
r_E=\rho+\mu e_x,\quad r_M=\rho-(1-\mu)e_x,\quad
R_E=\|r_E\|,\quad R_M=\|r_M\|.
\end{gathered}
$$

The free-body acceleration per $\lambda^2$ is

$$
a_{\lambda,\mathrm C}(\rho,u)=
-(1-\mu)\frac{r_E}{R_E^3}-\mu\frac{r_M}{R_M^3}
-\Omega^2\rho-2\Omega u.
$$

In components, with $g_E=(1-\mu)/R_E^3$ and $g_M=\mu/R_M^3$,

$$
\begin{aligned}
a_x&=2u_y+x-g_E(x+\mu)-g_M(x-1+\mu),\\
a_y&=-2u_x+y-(g_E+g_M)y,\\
a_z&=-(g_E+g_M)z.
\end{aligned}
$$

The fixed-time partial derivatives supplied by
[`cr3bp`](../toolbox/+coa/+orbit/cr3bp.m) are

$$
\begin{aligned}
A(\rho)&=\frac{\partial a_{\lambda,\mathrm C}}{\partial\rho}
=-(1-\mu)\left(\frac{I_3}{R_E^3}-\frac{3r_Er_E^{\mathsf T}}{R_E^5}\right)
-\mu\left(\frac{I_3}{R_M^3}-\frac{3r_Mr_M^{\mathsf T}}{R_M^5}\right)
-\Omega^2,\\
B&=\frac{\partial a_{\lambda,\mathrm C}}{\partial u}=-2\Omega.
\end{aligned}
$$

The model is singular at either primary. In the pulsating example, $\mu$
comes from the DE440 force parameters, not the standalone fixed-scale
configuration's nominal `config.mu`. The CR3BP terms assume unit separation
and unit rotation per $\lambda$; actual ephemeris $\omega$ does not replace
that assumption. If the ephemeris motion were circular, planar, and
constant-scale with $\omega=ne_z$, the two-body parts would reduce to the
usual CR3BP equations.

## 5. Tether geometry and radial law

The tether acts only between bodies 1 and 2. Set

$$
d=\rho_2-\rho_1,\quad w=u_2-u_1,\quad
\ell=\|d\|>0,\quad e=\frac d\ell,\quad
\Pi=I_3-ee^{\mathsf T},\quad q=\ell'=e^{\mathsf T}w.
$$

The dimensional endpoint separation, its physical rate, and its physical
acceleration are

$$
D=L\ell,\qquad
\dot D=\dot L\ell+Lnq,\qquad
\ddot D=\ddot L\ell+(2\dot L n+L\dot n)q+Ln^2\ell''.
$$

The geometric radial identity is

$$
\ell''=e^{\mathsf T}(a_2-a_1)+b,\qquad
b=\frac{w^{\mathsf T}w-q^2}{\ell}
=\frac{w^{\mathsf T}\Pi w}{\ell}.
$$

The reference $D_{\mathrm{ref}}(t)$ is specified in physical length, not as
a fixed fraction of Earth--Moon separation. The implemented spring-damper
target is

$$
\ddot D_{\mathrm{des}}=\ddot D_{\mathrm{ref}}
-k(D-D_{\mathrm{ref}})-c(\dot D-\dot D_{\mathrm{ref}}),
$$

where $k$ has units $1/\mathrm{s}^2$ and $c$ has units $1/\mathrm{s}$.
The corresponding pulsating radial target is

$$
g\equiv\ell''_{\mathrm{des}}=
\frac{\ddot D_{\mathrm{des}}-\ddot L\ell
-(2\dot L n+L\dot n)q}{Ln^2}.
$$

[`pulsatingTetherRadialTarget`](../toolbox/+coa/+orbit/pulsatingTetherRadialTarget.m)
computes $D$, $\dot D$, and $\ddot D_{\mathrm{des}}$;
[`pulsatingTetherAccel`](../toolbox/+coa/+orbit/pulsatingTetherAccel.m)
performs the conversion to $g$.

For the demo, the reference is linear in solver time:

$$
\bar D_{\mathrm{ref}}(\tau)=\bar D_{\mathrm{ref},0}
+\tau\,\bar D_{\mathrm{ref},\tau},\qquad
\bar D_{\mathrm{ref},\tau\tau}=0.
$$

The helper itself also accepts instantaneous nonzero reference acceleration.
The scaled values supplied to it obey

$$
\bar D=\frac D{L_*},\quad
\bar D_\tau=\frac{T_*}{L_*}\dot D,\quad
\bar D_{\tau\tau}=\frac{T_*^2}{L_*}\ddot D,\quad
\bar k=T_*^2k,\quad \bar c=T_*c.
$$

Replacing every physical-time quantity in the preceding tether equations by
its consistently scaled counterpart gives the same dimensionless $g$.
The default $D_{\mathrm{ref},0}$ is 200 km, $\dot D_{\mathrm{ref}}=0$,
$k=(2\pi/3300)^2\,\mathrm{s}^{-2}$, and
$c=2(2\pi/3300)\,\mathrm{s}^{-1}$.

## 6. Central correction and its complete Jacobians

Let $a_i^0=a^0(\rho_i,u_i,t)$ be the selected free-body
$\lambda$-acceleration and

$$
\eta=\frac{m_2}{m_1+m_2},\qquad
\Delta a^0=a_2^0-a_1^0,\qquad
T=e^{\mathsf T}\Delta a^0+b-g,\qquad q_T=Te.
$$

$T$ is a signed **relative acceleration**, not a force. The corrected
accelerations are

$$
a_1=a_1^0+\eta q_T,\qquad
a_2=a_2^0-(1-\eta)q_T,\qquad
a_3=a_3^0.
$$

Consequently $e^{\mathsf T}(a_2-a_1)+b=g$, and the correction has no
mass-weighted center-of-mass acceleration:
$(1-\eta)(a_1-a_1^0)+\eta(a_2-a_2^0)=0$.
The model allows $T<0$ (a push); it does not impose a unilateral
pulling-only tether. Coincident endpoints are rejected.

### 6.1 Geometry and target derivatives

All derivatives here are at **fixed time**, treating frame quantities,
reference values, and mass fraction as known inputs. Define the row vector

$$
p\equiv\frac{\partial q}{\partial d}
=\frac{(\Pi w)^{\mathsf T}}{\ell},\qquad
\frac{\partial q}{\partial w}=e^{\mathsf T},\qquad
\frac{\partial e}{\partial d}=\frac{\Pi}{\ell}.
$$

Then

$$
\frac{\partial b}{\partial d}
=-\frac{2q}{\ell}p-\frac b\ell e^{\mathsf T},
\qquad
\frac{\partial b}{\partial w}
=\frac{2(w-qe)^{\mathsf T}}{\ell}.
$$

Define the effective coefficients

$$
K=\frac{kL+c\dot L+\ddot L}{Ln^2},\qquad
C_d=\frac{cLn+2\dot L n+L\dot n}{Ln^2}.
$$

They are not new physical spring constants: they are the fixed-time
coefficients arising after converting the radial target to $\lambda$.
The derivatives of $g$ are

$$
\frac{\partial g}{\partial d}=-K e^{\mathsf T}-C_d p,\qquad
\frac{\partial g}{\partial w}=-C_d e^{\mathsf T}.
$$

Holding the free accelerations fixed while differentiating the geometric
terms of $T$, define the two row vectors

$$
\begin{aligned}
t_d&=\frac{(\Pi\Delta a^0)^{\mathsf T}}{\ell}
+\left(C_d-\frac{2q}{\ell}\right)p
+\left(K-\frac b\ell\right)e^{\mathsf T},\\
t_w&=\frac{2(w-qe)^{\mathsf T}}{\ell}+C_d e^{\mathsf T}.
\end{aligned}
$$

### 6.2 Include free-body partials and assemble endpoint blocks

Let $A_i=\partial a_i^0/\partial\rho_i$ and
$B_i=\partial a_i^0/\partial u_i$. The total scalar-tension derivatives are

$$
\begin{array}{ll}
T_{\rho_1}=-t_d-e^{\mathsf T}A_1,&
T_{\rho_2}=\phantom{-}t_d+e^{\mathsf T}A_2,\\
T_{u_1}=-t_w-e^{\mathsf T}B_1,&
T_{u_2}=\phantom{-}t_w+e^{\mathsf T}B_2.
\end{array}
$$

For $q_T=Te$, define its $3\times3$ partial blocks

$$
\begin{aligned}
Q_{\rho_1}&=eT_{\rho_1}-\frac{T}{\ell}\Pi,&
Q_{\rho_2}&=eT_{\rho_2}+\frac{T}{\ell}\Pi,\\
Q_{u_1}&=eT_{u_1},&
Q_{u_2}&=eT_{u_2}.
\end{aligned}
$$

The position and velocity Jacobians of $[a_1;a_2]$ are therefore

$$
\mathcal A_{12}=\begin{bmatrix}
A_1+\eta Q_{\rho_1}&\eta Q_{\rho_2}\\
-(1-\eta)Q_{\rho_1}&A_2-(1-\eta)Q_{\rho_2}
\end{bmatrix},\qquad
\mathcal B_{12}=\begin{bmatrix}
B_1+\eta Q_{u_1}&\eta Q_{u_2}\\
-(1-\eta)Q_{u_1}&B_2-(1-\eta)Q_{u_2}
\end{bmatrix}.
$$

This includes changes in tether direction, curvature, radial target, and
both free accelerations. It is the calculation in
[`pulsatingTetherAccel`](../toolbox/+coa/+orbit/pulsatingTetherAccel.m).
The formulas are valid for consistent physical or fixed-scaled frame
quantities. The state-only tether helper allows $0\le\eta\le1$; the noise
model and covariance propagator require $0<\eta<1$.

## 7. Continuous prediction and its linearization

Using any one selected free-body model, the state derivative in physical
time is

$$
f_t(t,x)\equiv\dot x
=n\begin{bmatrix}u_1\\u_2\\u_3\\a_1\\a_2\\a_3\end{bmatrix}.
$$

In solver time it is

$$
f_\tau(\tau,x)=\frac{dx}{d\tau}
=\bar n\begin{bmatrix}u_1\\u_2\\u_3\\a_1\\a_2\\a_3\end{bmatrix}
=T_* f_t.
$$

At fixed time, the complete $18\times18$ state Jacobians are

$$
F_t=\frac{\partial f_t}{\partial x}
=n\begin{bmatrix}
0_{9}&I_9\\
\operatorname{blkdiag}(\mathcal A_{12},A_3)&
\operatorname{blkdiag}(\mathcal B_{12},B_3)
\end{bmatrix},
\qquad F_\tau=T_*F_t.
$$

The payload has no tether cross blocks. The time variation of $n$, $L$,
and the reference is already present in the time-dependent RHS; it is not
differentiated with respect to the estimated state. Truth uses the ephemeris
free-body callback; the filter uses the CR3BP callback and its Jacobians.
The numerical integrator advances $\tau$, not $\lambda$.

## 8. Initialization and initial uncertainty

### 8.1 Tether and payload

At the initial epoch let $r_c,v_c$ be the fixed-scale rotating COM state
converted to physical units, let $\hat d$ be the configured unit direction
from the COM toward body 1, and let
$\omega_s=(2\pi/3300)e_z$ be the initial inertial spin vector expressed in
the initial rotating axes. With $D_0$ and $\dot D_0$ the configured initial
length and length rate,

$$
\begin{aligned}
r_1&=r_c+\eta D_0\hat d,&
r_2&=r_c-(1-\eta)D_0\hat d,\\
v_1&=v_c+\eta\big[\dot D_0\hat d+
D_0(\omega_s-\omega_0)\times\hat d\big],&
v_2&=v_c-(1-\eta)\big[\dot D_0\hat d+
D_0(\omega_s-\omega_0)\times\hat d\big].
\end{aligned}
$$

$\omega_0$ is the actual ephemeris frame rate at initialization. The
configured COM state itself is used numerically in the fixed-scale rotating
frame; only the tether's **relative** velocity is corrected for the frame
rate. The 55-minute spin is an initial condition, not an imposed later spin
history. Transform these endpoint states with Section 3.

The demo chooses the payload initial state by propagating the tether truth
forward to the final epoch and the catch mechanism's final state backward
under the free payload truth dynamics. Thus at the final epoch the nominal
payload and body 2 have matching position and velocity, up to integration
error. Both legs use the actual absolute solver times.

### 8.2 Initial covariance and sampling factor

The fixed-scale initialization uses independent isotropic errors in COM,
relative, and payload coordinates, separately for position and velocity.
For either position or velocity let $c$ denote the COM error, $d_r$ the
body-2-minus-body-1 error, and $p_3$ the payload error. The body errors are

$$
\begin{bmatrix}\delta r_1\\\delta r_2\\\delta r_3\end{bmatrix}
=M\begin{bmatrix}c\\d_r\\p_3\end{bmatrix},\qquad
M=\begin{bmatrix}I_3&-\eta I_3&0\\
I_3&(1-\eta)I_3&0\\0&0&I_3\end{bmatrix}.
$$

If $D_p$ and $D_v$ are the diagonal matrices of the corresponding
standard deviations, then

$$
A_y=\operatorname{blkdiag}(MD_p,MD_v),\qquad
P_y=A_yA_y^{\mathsf T},\qquad
A_x=J_*^{-1}A_y,\qquad
P_x=J_*^{-1}P_yJ_*^{-\mathsf T}=A_xA_x^{\mathsf T}.
$$

The factor is not required to be triangular. A standard normal draw
$\xi\sim\mathcal N(0,I_{18})$ produces the initial filter estimate
$x_{\rm truth}+A_x\xi$. Transforming the **full** covariance preserves the
position--velocity cross terms induced by $\bar L_\tau$. The factor and
covariance are produced by
[`tetherInitialCovariance`](../toolbox/+coa/+filter/tetherInitialCovariance.m)
and `PulsatingScenario.makeInitialEstimate`.

The default one-standard-deviation values are 100 km COM position, 10 m
relative position, 100 km payload position, 1 m/s COM velocity, 0.1 m/s
relative velocity, and 1 m/s payload velocity. They are converted to the
fixed scales before forming $D_p$ and $D_v$. These transformations treat the
frame quantities as known; uncertainty in the ephemeris or frame itself is
not part of this 18-state covariance.

## 9. Process noise and covariance propagation

### 9.1 Fixed-scale noise channels

The process noise is an effective white-acceleration uncertainty in the
fixed-scale rotating state, per unit solver time $\tau$. The four independent
channels have nonnegative PSDs $q_R,q_\perp,q_3,q_C$. Using the current
tether direction $e$ and $\Pi=I_3-ee^{\mathsf T}$, define

$$
G_R=\begin{bmatrix}0_{9\times1}\\ e/(1-\eta)\\-e/\eta\\0_{3\times1}\end{bmatrix},\qquad
G_\perp=\begin{bmatrix}0_{9\times3}\\ \Pi/(1-\eta)\\-\Pi/\eta\\0_{3\times3}\end{bmatrix},
$$

$$
G_3=\begin{bmatrix}0_{15\times3}\\I_3\end{bmatrix},\qquad
G_C=\begin{bmatrix}0_{9\times3}\\I_3\\I_3\\0_{3\times3}\end{bmatrix}.
$$

The fixed-scale diffusion covariance contribution is

$$
W_*=q_R G_RG_R^{\mathsf T}
+q_\perp G_\perp G_\perp^{\mathsf T}
+q_3G_3G_3^{\mathsf T}+q_CG_CG_C^{\mathsf T}.
$$

Equivalently, stack these four matrices as
$G=[G_R\ G_\perp\ G_3\ G_C]$ and let
$Q=\operatorname{diag}(q_R,q_\perp I_3,q_3I_3,q_CI_3)$. For white input
$\xi$ per unit $\tau$,

$$
\mathbb E[\xi(\tau)\xi(\sigma)^{\mathsf T}]=Q\delta(\tau-\sigma),
\qquad W_*=GQG^{\mathsf T}.
$$

Radial and transverse terms are equal-and-opposite *force-shaped* noises,
scaled by inverse endpoint mass fractions. $G_C$ is equal acceleration on
both endpoints, so it drives COM but not relative acceleration. $G_3$ drives
only the payload. These channels are assumed mutually independent. The
direction $e$ is the same in pulsating and fixed-scale rotating coordinates
because $L>0$. The implementation is
[`tetheredThreeBodyProcessNoise`](../toolbox/+coa/+orbit/tetheredThreeBodyProcessNoise.m).
The fixed-scale helper permits the common channel to be absent; the pulsating
EKF requires its field explicitly, even when its PSD is zero.
The direction-dependent $G$ is evaluated at the current estimated state;
the implemented EKF covariance equation uses this instantaneous diffusion
and does not propagate derivatives of $G$.

### 9.2 Transform diffusion and propagate covariance

At a fixed time, the fixed-scale state perturbation is $\delta y=J_*\delta x$.
Consequently the diffusion contribution in pulsating coordinates is

$$
W_\tau=J_*^{-1}W_*J_*^{-\mathsf T},\qquad
\frac{dP}{d\tau}=F_\tau P+PF_\tau^{\mathsf T}+W_\tau.
$$

For a physical-time derivative,

$$
W_t=\frac{1}{T_*}J_*^{-1}W_*J_*^{-\mathsf T},\qquad
\dot P=F_tP+PF_t^{\mathsf T}+W_t.
$$

The noise transform acts on covariance **per unit time**. The derivative
of $J_*$ belongs in the transformed deterministic dynamics, not as an
additional diffusion term. In particular, if $y=J_*x$ represents the
*same* dynamics in both coordinates,

$$
F_{y,\tau}=\frac{dJ_*}{d\tau}J_*^{-1}
+J_*F_\tau J_*^{-1}.
$$

This identity is not a claim that the demo's fixed-scale and pulsating
CR3BP approximations are the same dynamics. The MATLAB packed state is
$[x;\operatorname{vec}(P)]$, with MATLAB column-major vectorization and
$18+18^2=342$ entries.

If $L_*$ is expressed in metres, a physical white-acceleration PSD
$q_{\mathrm{phys}}$ in $\mathrm{m^2/s^3}$ and its fixed-scaled value obey

$$
q_*=\frac{T_*^3}{L_*^2}q_{\mathrm{phys}},\qquad
q_{\mathrm{phys}}=\frac{L_*^2}{T_*^3}q_*.
$$

With the demo's $L_*$ in kilometres, use $1000L_*$ in the conversion.
Applying physical acceleration noise to $\dot u$ has the factor $1/(Ln)$;
the additional time scaling above is still required for a white-noise PSD.

### 9.3 Example calibration and its assumptions

The default example uses the four-hour ephemeris-minus-pulsating-CR3BP
free-body acceleration mismatch, sampled every 30 seconds. For a mismatch
$\Delta a_i$ in physical rotating acceleration, form

$$
\Delta a_{\rm rel}=\Delta a_2-\Delta a_1,\qquad
\Delta a_{\rm COM}=(1-\eta)\Delta a_1+\eta\Delta a_2.
$$

Over an interval of duration $T$, the RMS quantities used for calibration
are the radial component and the transverse per-axis quantity

$$
\sigma_R^2=\frac1T\int_0^T(e^{\mathsf T}\Delta a_{\rm rel})^2dt,\qquad
\sigma_\perp^2=\frac1{2T}\int_0^T\|\Pi\Delta a_{\rm rel}\|^2dt,
$$

and the per-axis quantities

$$
\sigma_3^2=\frac1{3T}\int_0^T\|\Delta a_3\|^2dt,\qquad
\sigma_C^2=\frac1{3T}\int_0^T\|\Delta a_{\rm COM}\|^2dt.
$$

The numerical calculation uses time-weighted samples. For the chosen
averaging interval $\Delta=3300\ \mathrm{s}$, the effective physical PSDs
are

$$
\begin{gathered}
\gamma=\frac1{1-\eta}+\frac1\eta,\qquad
q_{R,\mathrm{phys}}=\frac{\Delta\sigma_R^2}{\gamma^2},\quad
q_{\perp,\mathrm{phys}}=\frac{\Delta\sigma_\perp^2}{\gamma^2},\\
q_{3,\mathrm{phys}}=\Delta\sigma_3^2,\qquad
q_{C,\mathrm{phys}}=\Delta\sigma_C^2.
\end{gathered}
$$

The divisor $\gamma^2$ accounts for the relative acceleration generated by
the two force-shaped endpoint channels. For the default four-hour trajectory
and $\eta=0.5$, the approximate PSDs in $\mathrm{m^2/s^3}$ are

| Channel | PSD |
|---|---:|
| Radial $q_R$ | $5.05\times10^{-7}$ |
| Transverse $q_\perp$ | $4.24\times10^{-10}$ |
| Payload $q_3$ | $2.99\times10^{-6}$ |
| Common $q_C$ | $1.22\times10^{-6}$ |

[`calibratedProcessNoise`](../examples/+tetherFilterDemoSupport/PulsatingScenario.m)
returns the fixed-scaled PSDs from these precomputed constants; it does not
recalibrate for a changed trajectory, mass fraction, or averaging interval.
The white model approximates effective uncertainty; it does not reproduce
persistent bias, correlation, or a particular mismatch history. The
calibration compares free-body accelerations, while tether forces affect the
realized trajectory. The demo propagates a deterministic truth: it does not
sample these process-noise channels in truth.

## 10. Measurement model in the pulsating state

The existing sensors are functions of the fixed-scale rotating state $y$,
not of $x$ directly. At the measurement epoch $\tau_k$, the adapter uses

$$
y=J_*(\tau_k)x,\qquad
h_x(x)=h_y(J_*x),\qquad
H_x=\frac{\partial h_x}{\partial x}=H_yJ_*.
$$

The measurement covariance $R$ remains in measurement space and does not
undergo the state-coordinate transform. In particular, range rate must use
$\bar v_i=\bar L_\tau\rho_i+\bar L\bar n u_i$, including the scale-rate
term. For two bodies,

$$
\bar r_i-\bar r_j=\bar L(\rho_i-\rho_j),\qquad
\bar v_i-\bar v_j=\bar L_\tau(\rho_i-\rho_j)
+\bar L\bar n(u_i-u_j).
$$

[`pulsatingMeasurementModels`](../toolbox/+coa/+meas/pulsatingMeasurementModels.m)
implements this chain rule. The following subsections spell out the existing
measurement functions and their fixed-scale Jacobians; applying $J_*$ then
gives their pulsating-state Jacobians.

For example, for a relative range and range rate, let
$d=\rho_i-\rho_j$, $w=u_i-u_j$, $\ell=\|d\|$, $e=d/\ell$,
$\Pi=I_3-ee^{\mathsf T}$, and $q=e^{\mathsf T}w$. Directly in the
pulsating variables the two outputs and their nonzero partials are

$$
\begin{aligned}
R&=\bar L\ell,&
\frac{\partial R}{\partial d}&=\bar L e^{\mathsf T},\\
R_\tau&=\bar L_\tau\ell+\bar L\bar n q,&
\frac{\partial R_\tau}{\partial d}
&=\bar L_\tau e^{\mathsf T}
+\frac{\bar L\bar n}{\ell}(\Pi w)^{\mathsf T},&
\frac{\partial R_\tau}{\partial w}&=\bar L\bar n e^{\mathsf T}.
\end{aligned}
$$

Here $R_\tau$ is the fixed-scaled range rate $dR/d\tau$, not a physical
metres-per-second measurement. Its body-$i$ and body-$j$ state blocks have
opposite signs. These expressions are also obtained from the generic
fixed-scale primitives and the adapter's chain rule.

### 10.1 Primitive functions and partial derivatives

In this section $p$ and $v$ are generic fixed-scale rotating position and
velocity vectors. Let $r=\|p\|>0$, $\hat p=p/r$, and
$P_p=I_3-\hat p\hat p^{\mathsf T}$.

**Range and range rate.** The range and its radial rate are

$$
\begin{aligned}
R(p)&=r,&
\frac{\partial R}{\partial p}&=\hat p^{\mathsf T},\\
R_\tau(p,v)&=\frac{p^{\mathsf T}v}{r}=\hat p^{\mathsf T}v,&
\frac{\partial R_\tau}{\partial p}
&=\frac{(v-R_\tau\hat p)^{\mathsf T}}{r},&
\frac{\partial R_\tau}{\partial v}&=\hat p^{\mathsf T}.
\end{aligned}
$$

The range value at $p=0$ is defined but its Jacobian is not; range rate is
undefined there.

**Direction angles.** Let $p=[p_x,p_y,p_z]^{\mathsf T}$,
$h=\sqrt{p_x^2+p_y^2}$, and $r^2=h^2+p_z^2$. The angle model and Jacobian are

$$
\begin{aligned}
\operatorname{ang}(p)&=\begin{bmatrix}
\operatorname{atan2}(p_y,p_x)\\
\operatorname{atan2}(p_z,h)
\end{bmatrix},\\
D_{\rm ang}(p)&=\begin{bmatrix}
-p_y/h^2&p_x/h^2&0\\
-p_xp_z/(r^2h)&-p_yp_z/(r^2h)&h/r^2
\end{bmatrix}.
\end{aligned}
$$

The second angle is equivalently $\arcsin(p_z/r)$. The model rejects the
$z$ axis, where $h=0$. These are angles of vectors in the modeled rotating
axes, not a station-dependent inertial observation model.

**Angular size.** For nonzero $a,b$, put
$\hat a=a/\|a\|$, $\hat b=b/\|b\|$,
$\zeta=\hat a^{\mathsf T}\hat b$, and
$\theta=\arccos(\operatorname{clip}(\zeta,-1,1))$. Then

$$
D_a\theta=-\frac{(\hat b-\zeta\hat a)^{\mathsf T}}
{\|a\|\sin\theta},\qquad
D_b\theta=-\frac{(\hat a-\zeta\hat b)^{\mathsf T}}
{\|b\|\sin\theta}.
$$

The angle value is defined for parallel and antiparallel vectors, but the
Jacobian is singular there; the implementation rejects it when
$\sin\theta<10^{-12}$. The cosine is clamped only against roundoff.
Finally, the position-fix primitive is $h_{\rm pnt}(p)=p$ with Jacobian $I_3$.

### 10.2 Stacked sensor groups

Let $P_i$ and $V_i$ be $3\times18$ selectors of $\bar r_i$ and $\bar v_i$
from $y$, and set $P_{ij}=P_i-P_j$, $V_{ij}=V_i-V_j$. Each input below is a
linear function of $y$. Its full Jacobian follows by multiplying its
primitive partials by the stated selectors. In the last identity,
$P_a$ and $P_b$ select the two inputs to the angular-size function:

$$
\begin{aligned}
D_yR(Py)&=D_pR\,P,\\
D_yR_\tau(Py,Vy)&=D_pR_\tau\,P+D_vR_\tau\,V,\\
D_y\operatorname{ang}(Py)&=D_{\rm ang}\,P,\\
D_y\theta(P_a y,P_b y)&=(D_a\theta)P_a+(D_b\theta)P_b.
\end{aligned}
$$

Selected groups are stacked in increasing bit order, with these values and
row orders:

| Bit | Group | Measurement rows |
|---:|---|---|
| 0 | Ground optical angles | $\operatorname{ang}(P_1y)$, $\operatorname{ang}(P_2y)$, $\operatorname{ang}(P_3y)$ |
| 1 | Camera / star tracker angles | $\operatorname{ang}(P_{23}y)$, $\operatorname{ang}(P_{21}y)$ |
| 2 | Camera angular size | $\theta(P_{13}y,P_{23}y)$ |
| 3 | DSN range | $R(P_1y),R(P_2y),R(P_3y)$ |
| 4 | DSN range rate | $R_\tau(P_1y,V_1y),R_\tau(P_2y,V_2y),R_\tau(P_3y,V_3y)$ |
| 5 | Crosslink range | $R(P_{23}y),R(P_{21}y)$ |
| 6 | Crosslink range rate | $R_\tau(P_{23}y,V_{23}y),R_\tau(P_{21}y,V_{21}y)$ |
| 7 | Position fixes | $P_1y,P_2y,P_3y$ |

These are the simplified models in
[`measurementModels`](../toolbox/+coa/+meas/measurementModels.m), not
explicit Earth-station, antenna, light-time, or bias models. The mask
$2^8-1=255$ selects all groups and gives $6+4+1+3+3+2+2+9=30$ rows.
`measurementGroups` identifies the stacked rows and marks both angle rows
of each group 0 and group 1 vector for wrapping; angular size is not wrapped.

### 10.3 Measurement covariance and units

The simulated observation is

$$
z_k=h_x(x_{{\rm truth},k})+\epsilon_k,\qquad
\epsilon_k\sim\mathcal N(0,R_k).
$$

The selected sensor covariance blocks are stacked block-diagonally. The
default one-standard-deviation values from
[`measurementCovariances`](../toolbox/+coa/+meas/measurementCovariances.m)
are:

| Sensor | Standard deviation |
|---|---:|
| Ground angles | $2$ arcsec per angle |
| Camera angles | $5$ arcsec per angle |
| Star-tracker angles | $10$ arcsec per angle |
| Angular size | $\sqrt{2}\,5$ arcsec |
| DSN range | $10$ m |
| DSN range rate | $1$ mm/s |
| Crosslink range | $1$ m |
| Crosslink range rate | $1$ mm/s |
| Position fix | $10$ m per axis |

Angles use $\pi/(180\cdot3600)$ radians per arcsecond. A range standard
deviation in metres is divided by $1000L_*$ when $L_*$ is in kilometres;
a range-rate standard deviation in metres per second is divided by
$1000L_*/T_*$. Squaring gives the appropriate variance. These covariances
describe sample noise, not sensor bias or drift.

## 11. Discrete iterated EKF update

At a measurement time let $x^-,P^-$ be the propagated prior, and let
$h=h_x$ be the pulsating-state measurement function above. Start the
iterated EKF at $\xi_1=x^-$. At iteration $i$, evaluate

$$
\begin{aligned}
H_i&=\left.\frac{\partial h}{\partial x}\right|_{\xi_i},&
R_i&=R(\xi_i),\\
S_i&=H_iP^-H_i^{\mathsf T}+R_i,&
K_i&=P^-H_i^{\mathsf T}S_i^{-1},\\
\nu_i&=\operatorname{wrap}\!\left(z-h(\xi_i)\right)
-H_i(x^--\xi_i),&
\xi_{i+1}&=x^-+K_i\nu_i.
\end{aligned}
$$

`wrap` maps only the configured angular residual rows to $[-\pi,\pi)$.
The first iteration is the ordinary EKF update because $\xi_1=x^-$.
The implementation solves linear systems rather than explicitly inverting
$S_i$ and rejects a non-positive-definite innovation covariance. It stops
after the configured maximum or, after at least two iterations, when

$$
(\xi_{i+1}-\xi_i)^{\mathsf T}(P^-)^{-1}
(\xi_{i+1}-\xi_i)<10^{-6}.
$$

The final iterate is $x^+$, and with the **last** $H_i,K_i,R_i$, the
Joseph-form covariance and post-fit residual are

$$
\begin{aligned}
P^+&=(I-K_iH_i)P^-(I-K_iH_i)^{\mathsf T}
+K_iR_iK_i^{\mathsf T},\\
P^+&\leftarrow \frac12(P^++P^{+\mathsf T}),\\
r^+&=\operatorname{wrap}(z-h(x^+)).
\end{aligned}
$$

The returned pre-fit innovation and its covariance are from the **first**
iteration; the returned gain and residual covariance use the final
linearization. The latter is reported as
$R_i-H_iP^+H_i^{\mathsf T}$. These quantities remain available for the
innovation and residual plots. The demo uses at most five iterations.

## 12. Reporting, error covariance, and consistency

At each epoch, the example reports in fixed-scale rotating coordinates:

$$
\hat y=J_*\hat x,\qquad
e_y=J_*e_x,\qquad
P_y=J_*P_xJ_*^{\mathsf T},\qquad
K_y=J_*K_x.
$$

Truth and estimate must be transformed at the **same** epoch. The full
covariance transform is required, including cross terms. Dimensional
rotating coordinates and covariance follow from

$$
S_*=\operatorname{diag}(L_*I_9,(L_*/T_*)I_9),\qquad
y_{\rm dim}=S_*y,\qquad
P_{\rm dim}=S_*P_yS_*^{\mathsf T}.
$$

If $L_*$ is in kilometres, the velocity block of $y_{\rm dim}$ is in
km/s; multiply it by $1000$ for m/s. Standard deviations are the square
roots of the diagonal covariance entries after the desired conversion.
`scenario.truth_solution` itself remains in the selected propagation
coordinates.

For an error $e$ and nonsingular covariance $P$ in the same frame and
units, the whole-state normalized estimation error squared is

$$
\mathrm{NEES}=e^{\mathsf T}P^{-1}e.
$$

It is invariant under the nonsingular map $J_*$. For a body block, use its
six rows $[\rho_i;u_i]$ and the corresponding $6\times6$ covariance
submatrix; the per-body transform does not mix bodies and preserves that
block's NEES. With $N$ independent trials, the per-update average is

$$
\mathrm{ANEES}_k=\frac1N\sum_{j=1}^N \mathrm{NEES}_{j,k}.
$$

Under the ideal assumptions that the individual statistics are independent
$\chi^2_m$ variates, a two-sided confidence region at level $1-\alpha$ is

$$
\left[
\frac{\chi^2_{\alpha/2,Nm}}N,\qquad
\frac{\chi^2_{1-\alpha/2,Nm}}N
\right].
$$

Here $\chi^2_{p,\nu}$ is the $p$ quantile of a chi-square distribution with
$\nu$ degrees of freedom; $m=18$ for the whole state and $m=6$ for each body
block. In the demo
the truth has no sampled process noise and the model and measurements are
nonlinear, so these nominal bounds are a diagnostic reference, not a
guarantee that the ideal chi-square assumptions hold. The Monte Carlo uses
each trial's own covariance, not the reference trial's covariance, for NEES.

## 13. Default scenario and an earlier matched comparison

The default configuration is four hours, with six updates at 35, 70, 105,
140, 175, and 210 minutes; the last is 30 minutes before nominal rendezvous.
It starts at ET 850243598.7593319 s, uses $L_*=384400$ km and
$T_*=375190.258892627$ s, $\eta=0.5$, and the 200 km tether and 55-minute
initial spin described above. See
[`scenarioConfig`](../examples/+tetherFilterDemoSupport/scenarioConfig.m)
and [`demoConfig`](../examples/+tetherFilterDemoSupport/demoConfig.m).

The former `examples/tetherFilterComparison.m`, removed from the repository
but kept at Git tag `pre-reorganization`, ran 100 paired trials with seed 1
for ephemeris truth with pulsating and fixed-scale filters, plus a matched
CR3BP truth/filter control. It used the same
calibrated physical noise channels, initial physical state and covariance,
and measurement schedule. The control's initial velocity and its covariance
were adjusted for the initial frame-rate difference; its final state need
not rendezvous. At the six update epochs, the independently propagated
ephemeris truths in the two representations agreed within 0.45 mm in each
position component and 0.97 mm in tether separation.

Whole-state ANEES in that run was:

| Time (min) | Ephemeris / pulsating | Ephemeris / fixed | CR3BP / CR3BP |
|---:|---:|---:|---:|
| 35 | 17.65 | 18.37 | 17.66 |
| 70 | 14.83 | 230.94 | 14.42 |
| 105 | 15.01 | 88.98 | 14.77 |
| 140 | 14.11 | 108.43 | 13.52 |
| 175 | 14.92 | 104.31 | 14.18 |
| 210 | 16.08 | 107.88 | 15.01 |

The nominal 95% mean bounds were $[16.84,19.19]$. The pulsating and
matched-model cases fell below the lower bound after the first update, while
the fixed-scale case exceeded the upper bound. These observations are
scenario-specific and subject to the noise and nonlinearity caveats above;
they are not a proof of consistency or a comparison with an earlier 24-hour
scenario.

Along the ephemeris truth, the RMS/peak magnitude of the free-body
ephemeris-minus-pulsating-CR3BP acceleration mismatch, including frame-motion
terms, was respectively $4.20/5.77$, $4.09/5.76$, $5.21/5.21$, $3.33/3.36$,
and $4.95/4.98$, all times $10^{-5}\ \mathrm{m/s^2}$, for body 1, body 2,
payload, tether COM, and body 2 relative to body 1. The comparison script
reported all per-body ANEES and individual NEES ranges, and saved the full
per-run statistics.

## 14. Checks and limits of the implementation

The focused checks in the repository include:

- Circular and varying-separation frame scales, state and acceleration map
  round trips, and transformed ephemeris acceleration.
- Physical radial target, central correction, mass-weighted cancellation,
  and finite-difference endpoint and complete-state Jacobians.
- Fixed-scale/pulsating noise covariance equivalence, full covariance
  transformation, and a circular matched-model propagation and update.
- Measurement values, chain-rule Jacobians, range rates, reporting
  transformations, and state-error NEES invariance.
- Synthetic ephemeris truth, rendezvous, and the CR3BP-only path without
  DE440.

See the unit tests under [`tests/unit`](../tests/unit/) and the
[`ephem_integrator` documentation](../external/ephem_integrator/docs/) for
the respective public contracts. These checks do not remove the need to
validate sensor models, process noise, frame ephemerides, numerical
tolerances, and filter consistency for the user's eventual analysis.
