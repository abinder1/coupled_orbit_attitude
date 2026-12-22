% Copyright (c) 2026 Andrew Binder

function [a, da_dp, da_dv, tension] = springDamperAccel(t, x1, x2, eta, ...
                                                        reference, accel_fn)
    % SPRINGDAMPERACCEL Two masses driven toward a prescribed tether length.
    %   a = coa.tether.springDamperAccel(t, x1, x2, eta, reference, ...
    %       accel_fn) returns the stacked 6x1 accelerations [a1; a2] of two
    %   masses with states x1 = [p1; v1] and x2 = [p2; v2]. Instead of enforcing
    %   the reference length exactly, as the rigid model of
    %   docs/derivations/lagrangian_based.tex does, a tension along the line of
    %   sight acts as a spring and damper on the length and length-rate errors.
    %   It is chosen so that L = |p2 - p1| obeys
    %
    %       L_ddot = reference.acceleration ...
    %                - reference.stiffness * (L - reference.length) ...
    %                - reference.damping * (L_dot - reference.rate),
    %
    %   which includes the centripetal term (|d_dot|^2 - L_dot^2) / L. Without
    %   that term the spring would have to carry the full spin load and the
    %   system becomes very stiff.
    %   Implements eq:sd-radial-accel (docs/derivations/ekf_equations.tex).
    %
    %   reference is the struct coa.tether.linearReference returns, evaluated at
    %   the same t: length, rate and acceleration of the reference, stiffness
    %   (1/time^2, wn^2) and damping (1/time, 2 zeta wn). Inside an ODE
    %   right-hand side, build it at every call. Other fields are ignored.
    %
    %   [a, da_dp, da_dv] = coa.tether.springDamperAccel(...) also returns
    %   the 6x6 partials of [a1; a2] with respect to [p1; p2] and [v1; v2].
    %   accel_fn must then return its own Jacobians,
    %   [a, da_dp, da_dv] = accel_fn(t, x). Unlike the rigid model, the
    %   length rate is the measured |d|-dot rather than reference.rate, so
    %   the Jacobian is exact for the off-constraint states this model allows.
    %
    %   [a, da_dp, da_dv, tension] = coa.tether.springDamperAccel(...)
    %   also returns the scalar tension, the relative acceleration (force
    %   divided by reduced mass) the tether applies along the line of sight. It
    %   is positive when the tether pulls the masses together. Request fewer
    %   outputs to skip the Jacobian work.
    %
    %   Notes:
    %     - The gains act on the relative coordinate, so they do not depend on
    %       the individual masses. The tension is split with weights eta and
    %       -(1 - eta) so the mass-weighted acceleration is unchanged.
    %     - The tension is not clipped at zero, so the tether can push as well
    %       as pull. With stiffness = damping = 0 and a state that already
    %       satisfies the length and rate, the result equals the rigid
    %       constraint acceleration.
    %     - The state must not have coincident masses (|p2 - p1| = 0), and
    %       reference.length must be positive.
    arguments
        t (1, 1) double {mustBeFinite} % same time units as reference
        x1 (6, 1) double % [position; velocity] of mass 1
        x2 (6, 1) double % [position; velocity] of mass 2
        eta (1, 1) double {mustBeGreaterThanOrEqual(eta, 0), ...
                           mustBeLessThanOrEqual(eta, 1)} % m2 / (m1 + m2)
        reference (1, 1) struct % fields checked by coa.tether.radialTarget
        accel_fn (1, 1) function_handle % a = accel_fn(t, x), one free mass
    end
    % The tether model interface: endpoint states plus the length law.
    %| pragma Justify(metric, "parameters", "tether model interface");

    % A fixed frame (separation 1, rate 0, acceleration 0) reduces the
    % pulsating-coordinate coa.tether.pulsatingTetherAccel to this model exactly.
    frame = struct('separation', 1, 'separation_rate', 0, 'separation_accel', 0);

    % Forward only the requested outputs, so callbacks without Jacobians work.
    if nargout > 1
        [a, da_dp, da_dv, tension] = ...
            coa.tether.pulsatingTetherAccel(t, x1, x2, eta, frame, reference, accel_fn);
    else
        a = coa.tether.pulsatingTetherAccel(t, x1, x2, eta, frame, reference, accel_fn);
    end
end
