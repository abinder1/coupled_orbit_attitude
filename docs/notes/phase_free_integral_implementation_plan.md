# Phase-free integral continuation: implementation plan

This plan records the decisions made after restoring the continuous integral.
It is a design for review, not an implemented or validated phase-free solver.
Preserve the existing fixed-phase mode and its padded experiments unchanged.

## 1. Physical and numerical choices

- Every segment of the phase-free trajectory is retained; there are no
  trajectory padding revolutions in this mode. Ephemeris data may still need
  loading margins outside the trajectory.
- The caller supplies a positive fixed total duration in physical days.
  Convert it to solver time using the prepared ephemeris time scale. Divide
  the integral by this same fixed solver-time duration.
- Divide the interval uniformly in physical time. Since the solver time scale
  is fixed, this is also a uniform solver-time mesh. Hold the start epoch
  fixed and derive all patch epochs and durations from this mesh.
- Remove epoch and duration variables from the phase-free KKT problem.
  State continuity is still enforced. Time continuity and the fixed total
  duration hold by construction, including during trial evaluations.
- There is no phase-increment or phase-rate penalty: the ephemeris dynamics
  may cause phase to drift relative to the CR3BP. There is also no epoch
  penalty in this mode; fixing the mesh removes that representation freedom.
- Pin the first patch's projected phase to the reference's starting phase.
  This removes the global phase null direction at epsilon zero. It is a real
  starting-phase constraint, not merely a harmless gauge choice at nonzero
  epsilon; subsequent phase drift remains free.
- Require increasing **patch** phases. This is a sampled guard, not a proof
  that phase increases between patches. On reversal, reject and retry in
  adaptive mode; fixed-step mode stops with the reason.

## 2. Continuous objective

For segment $i$, let $x_i(\tau;X,\epsilon)$ be the propagated pulsating
state on its fixed interval $[\tau_i,\tau_{i+1}]$. Let

$$
\widehat{x}_i(\tau) =
\begin{bmatrix}
\rho_i(\tau)\\
v_i(\tau)/\bar n(\tau)
\end{bmatrix},\qquad
r_i(\tau)=\widehat{x}_i(\tau)-h(\theta_i(\tau)),
$$

where $h$ is the CR3BP halo in Kepler-time state units and $S$ is a positive
diagonal metric, defaulting to the identity. Select $\theta_i(\tau)$ as a
**local** weighted projection:

$$
h'(\theta)^{\mathsf T}S r=0,\qquad
a=h'(\theta)^{\mathsf T}S h'(\theta)
  -h''(\theta)^{\mathsf T}S r>0.
$$

The fixed-duration mean-square shape cost is

$$
J(X,\epsilon)=
\frac{1}{2T}\sum_{i=1}^{N}
\int_{\tau_i}^{\tau_{i+1}}r_i(\tau)^{\mathsf T}S r_i(\tau)\,d\tau,
\qquad T=\tau_{N+1}-\tau_1.
$$

The integral covers propagated segment interiors; an unweighted patch sum is
not a substitute. Its value and weights are not directly comparable to the
old `1e-3` patch-cost benchmark. Patch states need not match during a Newton
trial, so each segment is integrated from its own patch until continuity is
restored.

## 3. Derivatives and KKT system

At fixed solver time and mesh, define the state scaling $L$, segment state
transition matrix $\Phi$, and epsilon sensitivity $w$:

$$
L(\tau)=\operatorname{diag}(I_3,\bar n(\tau)^{-1}I_3),\quad
B=L\Phi,\quad b=Lw,\quad
P=I-h'(\theta)\frac{h'(\theta)^{\mathsf T}S}{a}.
$$

The fixed-time integral gradient with respect to the segment's initial patch
state follows from normality:

$$
\nabla_{x_i}J=\frac{1}{T}
\int_{\tau_i}^{\tau_{i+1}}B^{\mathsf T}Sr\,d\tau.
$$

Use the projected residual Jacobians $R_X=PB$ and $R_\epsilon=Pb$ for the
Gauss--Newton cost Hessian and mixed epsilon contribution:

$$
H_{ii}^{\mathrm{GN}}=\frac{1}{T}\int R_X^{\mathsf T}S R_X\,d\tau,
\qquad
g_{\epsilon,i}^{\mathrm{GN}}=
\frac{1}{T}\int R_X^{\mathsf T}S R_\epsilon\,d\tau.
$$

The mixed expression is an **approximation**, not the exact epsilon
derivative of the gradient; it omits residual-weighted second derivatives.
The current Gauss--Newton KKT approximation also omits mixed derivatives of
the constraint Jacobian. Compare the resulting tangent with independent
finite differences on fixtures; do not silently claim exactness.

The initial phase anchor uses the local projected phase and its implicit
state derivative:

$$
\theta_1-\theta_{\mathrm{start}}=0,\qquad
\frac{\partial\theta_1}{\partial x_1}
=\frac{h'(\theta_1)^{\mathsf T}S L(\tau_1)}{a_1}.
$$

Check conditioning explicitly: fixing the mesh and start phase removes the
known gauge directions, but does not guarantee that every problem is
well-conditioned. Preserve the reference correction gate, adjusted to the
phase-free constraint and fixed mesh; do not bypass a failed gate.

## 4. Projection and quadrature

- Reuse each segment's existing augmented state, STM and epsilon-sensitivity
  propagation; obtain interior quantities from its `ode113` dense output.
  Avoid a single long propagation and avoid independently propagating the
  same segment for cost and constraints where a shared evaluation is practical.
- Use adaptive quadrature separately on the segment integrals. Refine and
  compare successive estimates for the cost and its needed derivatives;
  report failure if refinement limits are reached. These are error estimates,
  not rigorous error bounds.
- Quadrature adapts on each evaluation. The selected rule can change across a
  refinement threshold, making the numerical objective slightly nonsmooth.
  Test this effect explicitly rather than claiming exact smoothness or a
  rigorous bound.
- Use the last accepted unwrapped patch phases as fixed seeds during an
  attempt. Interpolate them to interior quadrature times; solve for a nearby
  local weighted projection, retaining its branch where reliable.
- Verify projection normality and safely positive curvature. Near a focal
  point, ambiguous branch, or unresolvable numerical seam, report a specific
  projection failure; do not treat a curvature safeguard as proof of
  uniqueness. This is a local projection, not a global-minimum guarantee.
- Reject failed line-search trials. Reject a continuation attempt if its
  predictor or corrector cannot be evaluated; adaptive mode may reduce and
  retry, while fixed-step mode stops. Update phase seeds only after an
  accepted point. Do not mask unrelated integration or programming errors.
- Allocate a small, explicit fraction of the corrector residual tolerance to
  estimated quadrature gradient error; an initial 10% budget is a proposal to
  verify on fixtures, not a demonstrated accuracy guarantee. Determine
  cost, Hessian and mixed-derivative tolerances and refinement limits from
  fixture results. Independently tighten ODE tolerances: quadrature refinement
  alone cannot measure dense-output integration error.

## 5. Staged implementation and review gates

1. **Derive and review.** Write the integral, local projection, initial-phase
   constraint, fixed mesh, exact first derivatives, Gauss--Newton
   approximations and omitted terms in the LaTeX derivation and nomenclature.
   Define error budgets and the phase-free input/output contract before code.
2. **Fixed-time reference.** Build a uniform, no-padding reference for the
   caller-specified duration. Construct it from the periodic halo and
   accumulated Kepler phase rather than relying on one unstable long halo
   propagation. Verify conversion from days, mesh spacing, endpoint, phase
   anchor, and the one-correction reference gate.
3. **Projection.** Implement and test local weighted projection, accepted
   branch seeds, curvature and seam failure handling, and analytic
   sensitivities. Check independent finite differences away from seams.
4. **Segment integral.** Reuse segment dense output for adaptive quadrature
   and assemble the cost, exact gradient, Gauss--Newton Hessian and approximate
   epsilon contribution. Test fixed-time integrals, quadrature and ODE
   refinement, nonzero-residual gradient checks, and behavior near changes of
   quadrature rule. Compare the epsilon approximation with finite differences
   and report its observed error.
5. **KKT and continuation.** Extend the current cost interface or introduce a
   shared segment evaluation so the explicitly epsilon-dependent cost supplies
   its mixed Gauss--Newton contribution. Use fixed patch-state unknowns,
   state-continuity constraints and the initial-phase anchor in phase-free
   mode. Test conditioning, reference correction, phase-reversal retries,
   projection failures, branch-seed updates, landing and incomplete runs.
6. **Integration and reporting.** Preserve fixed-phase behavior and its
   existing API. Reconstruct full patch data for phase-free results, progress
   callbacks and continuation snapshots. Report the duration, mesh, normalized
   integral, projected phases, guard failures and numerical accuracy settings.
   Clarify which existing fixed-phase options are inapplicable; do not silently
   imply that a phase or epoch penalty is active.
7. **Metrics and documentation.** Implement the approved S-weighted local
   projection metrics. Apolune/lobe grouping, angular spread, x-z crossing
   correspondence and metric-specific tolerances still need user decisions.
   Update the guide, nomenclature, changelog and equation-to-code links.
8. **Validation and ablations.** Run focused tests and `buildtool clean test`;
   automated circular fixtures are approved. Slow DE440 experiments or
   ablations require explicit user approval. Since the phase penalty is
   removed, the previously proposed phase-weight ablation no longer applies;
   decide on any replacement comparisons with the user.

Use atomic commits and stop for review at checkpoints. Do not push, open a PR
or merge without approval.
