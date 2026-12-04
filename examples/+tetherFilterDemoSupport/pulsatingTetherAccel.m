% Copyright (c) 2026 Andrew Binder

function [acceleration, da_dp, da_du, tension] = ...
        pulsatingTetherAccel(time, state_1, state_2, eta, frame, reference, accel_fn)
    % PULSATINGTETHERACCEL Apply a central tether in pulsating coordinates.
    % States are [rho; u], where u = d(rho)/d(lambda). The callback returns
    % d^2(rho)/d(lambda)^2; when Jacobians are requested it must also return
    % 3-by-3 position and velocity partials at fixed time.
    %
    % frame fields: separation, separation_rate, separation_accel, rate,
    % rate_dot. reference fields: length, rate, acceleration, stiffness,
    % damping. All frame and reference quantities use consistent physical or
    % fixed-scaled length/time units, with reference values at this epoch.
    % Outputs are [a1; a2], its 6-by-6 partials with respect to [rho1; rho2]
    % and [u1; u2], and signed relative acceleration tension. Tension is not
    % clipped: it is positive for a pull and negative for a push.
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        state_1 (6, 1) double {mustBeReal, mustBeFinite}
        state_2 (6, 1) double {mustBeReal, mustBeFinite}
        eta (1, 1) double {mustBeReal, mustBeFinite, ...
                           mustBeGreaterThanOrEqual(eta, 0), ...
                           mustBeLessThanOrEqual(eta, 1)}
        frame (1, 1) struct
        reference (1, 1) struct
        accel_fn (1, 1) function_handle
    end

    validateattributes(frame.separation_accel, {'double'}, ...
                       {'real', 'finite', 'scalar'}, ...
                       mfilename, 'frame.separation_accel');
    validateattributes(frame.rate_dot, {'double'}, ...
                       {'real', 'finite', 'scalar'}, mfilename, 'frame.rate_dot');
    L = frame.separation;
    L_dot = frame.separation_rate;
    L_ddot = frame.separation_accel;
    n = frame.rate;
    n_dot = frame.rate_dot;
    relative = state_2 - state_1;
    target = @tetherFilterDemoSupport.pulsatingTetherRadialTarget;
    [desired, ~, ~, ell, direction, ell_rate] = ...
        target(relative, L, L_dot, n, reference.length, reference.rate, ...
               reference.acceleration, reference.stiffness, reference.damping);
    transport = 2 * L_dot * n + L * n_dot;
    desired_pulsating = (desired - L_ddot * ell - transport * ell_rate) / (L * n^2);
    w = relative(4:6);
    curvature = (dot(w, w) - ell_rate^2) / ell;

    if nargout > 1
        [a1, a1_dp, a1_du] = accel_fn(time, state_1);
        [a2, a2_dp, a2_du] = accel_fn(time, state_2);
    else
        a1 = accel_fn(time, state_1);
        a2 = accel_fn(time, state_2);
    end
    validateattributes(a1, {'double'}, {'real', 'finite', 'size', [3, 1]}, ...
                       mfilename, 'body 1 free acceleration');
    validateattributes(a2, {'double'}, {'real', 'finite', 'size', [3, 1]}, ...
                       mfilename, 'body 2 free acceleration');
    relative_accel = a2 - a1;
    tension = dot(direction, relative_accel) + curvature - desired_pulsating;
    correction = tension * direction;
    acceleration = [a1 + eta * correction; a2 - (1 - eta) * correction];

    if nargout > 1
        validateattributes(a1_dp, {'double'}, {'real', 'finite', 'size', [3, 3]}, ...
                           mfilename, 'body 1 position Jacobian');
        validateattributes(a2_dp, {'double'}, {'real', 'finite', 'size', [3, 3]}, ...
                           mfilename, 'body 2 position Jacobian');
        validateattributes(a1_du, {'double'}, {'real', 'finite', 'size', [3, 3]}, ...
                           mfilename, 'body 1 velocity Jacobian');
        validateattributes(a2_du, {'double'}, {'real', 'finite', 'size', [3, 3]}, ...
                           mfilename, 'body 2 velocity Jacobian');
        transverse = eye(3) - direction * direction';
        rate_dd = (transverse * w)' / ell;
        % Fixed-time derivatives of the transformed radial target.
        stiffness_eff = (reference.stiffness * L + reference.damping * L_dot + ...
                         L_ddot) / (L * n^2);
        damping_eff = (reference.damping * L * n + transport) / (L * n^2);
        tension_dd = (transverse * relative_accel)' / ell + ...
                     (damping_eff - 2 * ell_rate / ell) * rate_dd + ...
                     (stiffness_eff - curvature / ell) * direction';
        tension_dw = 2 * (w - ell_rate * direction)' / ell + ...
                     damping_eff * direction';

        tension_dp1 = -tension_dd - direction' * a1_dp;
        tension_dp2 = tension_dd + direction' * a2_dp;
        tension_du1 = -tension_dw - direction' * a1_du;
        tension_du2 = tension_dw + direction' * a2_du;
        turning = tension * transverse / ell;
        correction_dp1 = direction * tension_dp1 - turning;
        correction_dp2 = direction * tension_dp2 + turning;
        correction_du1 = direction * tension_du1;
        correction_du2 = direction * tension_du2;

        comp = 1 - eta;
        da_dp = [a1_dp + eta * correction_dp1, eta * correction_dp2; ...
                 -comp * correction_dp1, a2_dp - comp * correction_dp2];
        da_du = [a1_du + eta * correction_du1, eta * correction_du2; ...
                 -comp * correction_du1, a2_du - comp * correction_du2];
    end
end
