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
    %   Inputs:
    %     t               scalar time, in the same units as length_dot.
    %     x1, x2          6x1 states [position; velocity] of each mass.
    %     eta             m2 / (m1 + m2), in [0, 1].
    %     initial_length  L(0), positive.
    %     length_dot      constant rate of change of the reference length.
    %     stiffness       k >= 0, length-error gain in 1/time^2 (k = wn^2).
    %     damping         c >= 0, rate-error gain in 1/time (c = 2 * zeta * wn).
    %     accel_fn        function handle returning the unconstrained acceleration
    %                     of one mass, a = accel_fn(t, x), at the current time t.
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
    %     - This is coa.tether.correction with a fixed frame (separation 1,
    %       zero separation rate and acceleration).
    arguments
        t (1, 1) double {mustBeFinite}
        x1 (6, 1) double
        x2 (6, 1) double
        eta (1, 1) double {mustBeGreaterThanOrEqual(eta, 0), ...
                           mustBeLessThanOrEqual(eta, 1)}
        initial_length (1, 1) double {mustBePositive, mustBeFinite}
        length_dot (1, 1) double {mustBeFinite}
        stiffness (1, 1) double {mustBeNonnegative, mustBeFinite}
        damping (1, 1) double {mustBeNonnegative, mustBeFinite}
        accel_fn (1, 1) function_handle
    end

    % A fixed frame (separation 1, rate 0, acceleration 0) reduces the
    % pulsating-coordinate correction to this model exactly.
    frame = struct('separation', 1, 'separation_rate', 0, 'separation_accel', 0);
    reference = struct('length', initial_length + length_dot * t, ...
                       'rate', length_dot, 'acceleration', 0, ...
                       'stiffness', stiffness, 'damping', damping);

    % Forward only the requested outputs, so callbacks without Jacobians work.
    if nargout > 1
        [a, da_dp, da_dv, tension] = coa.tether.correction(t, x1, x2, eta, frame, ...
                                                           reference, accel_fn);
    else
        a = coa.tether.correction(t, x1, x2, eta, frame, reference, accel_fn);
    end
end
