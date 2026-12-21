% Copyright (c) 2026 Andrew Binder

function [a, da_dp, da_dv, tension] = springDamperAccel(t, x1, x2, eta, ...
                                                        initial_length, ...
                                                        length_dot, ...
                                                        stiffness, damping, ...
                                                        accel_fn)
    % SPRINGDAMPERACCEL Two masses driven toward a prescribed tether length.
    %   a = coa.tether.springDamperAccel(t, x1, x2, eta, initial_length, ...
    %   length_dot, stiffness, damping, accel_fn) returns the stacked 6x1
    %   accelerations [a1; a2] of two masses with states x1 = [p1; v1] and
    %   x2 = [p2; v2]. Instead of enforcing |p2 - p1| = L(t) exactly, as the
    %   rigid model of docs/derivations/lagrangian_based.tex does, a tension along
    %   the line of sight acts as a spring and damper on the length and
    %   length-rate errors relative to
    %
    %       L(t) = initial_length + length_dot * t.
    %
    %   The tension is chosen so that the length obeys
    %
    %       L_ddot = -stiffness * (L - L_ref) - damping * (L_dot - L_dot_ref),
    %
    %   which includes the centripetal term (|d_dot|^2 - L_dot^2) / L. Without
    %   that term the spring would have to carry the full spin load and the
    %   system becomes very stiff.
    %   Implements eq:sd-radial-accel (docs/derivations/ekf_equations.tex).
    %
    %   [a, da_dp, da_dv] = coa.tether.springDamperAccel(...) also returns
    %   the 6x6 partials of [a1; a2] with respect to [p1; p2] and [v1; v2].
    %   accel_fn must then return its own Jacobians,
    %   [a, da_dp, da_dv] = accel_fn(t, x). Unlike the rigid model, the
    %   length rate is the measured |d|-dot rather than the constant length_dot,
    %   so the Jacobian is exact for the off-constraint states this model allows.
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
    %       L(t) must stay positive.
    arguments
        t (1, 1) double {mustBeFinite} % same time units as length_dot
        x1 (6, 1) double % [position; velocity] of mass 1
        x2 (6, 1) double % [position; velocity] of mass 2
        eta (1, 1) double {mustBeGreaterThanOrEqual(eta, 0), ...
                           mustBeLessThanOrEqual(eta, 1)} % m2 / (m1 + m2)
        initial_length (1, 1) double {mustBePositive, mustBeFinite} % L(0)
        length_dot (1, 1) double {mustBeFinite}
        stiffness (1, 1) double {mustBeNonnegative, mustBeFinite} % 1/time^2, wn^2
        damping (1, 1) double {mustBeNonnegative, mustBeFinite} % 1/time, 2 zeta wn
        accel_fn (1, 1) function_handle % a = accel_fn(t, x), one free mass
    end
    % The length law's scalar gains, kept separate for callers and tests.
    %| pragma Justify(metric, "parameters", "scalar length law");

    % A fixed frame (separation 1, rate 0, acceleration 0) reduces the
    % pulsating-coordinate coa.tether.correction to this model exactly.
    frame = struct('separation', 1, 'separation_rate', 0, 'separation_accel', 0);
    reference = coa.tether.linearReference(t, initial_length, length_dot, ...
                                           stiffness, damping);

    % Forward only the requested outputs, so callbacks without Jacobians work.
    if nargout > 1
        [a, da_dp, da_dv, tension] = coa.tether.correction(t, x1, x2, eta, frame, ...
                                                           reference, accel_fn);
    else
        a = coa.tether.correction(t, x1, x2, eta, frame, reference, accel_fn);
    end
end
