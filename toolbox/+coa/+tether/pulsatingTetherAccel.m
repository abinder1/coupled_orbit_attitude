% Copyright (c) 2026 Andrew Binder

function [acceleration, da_dp, da_du, tension] = ...
        pulsatingTetherAccel(time, state_1, state_2, eta, frame, reference, accel_fn)
    % PULSATINGTETHERACCEL Accelerations of a tethered pair in pulsating coordinates.
    %   [a, da_dp, da_du, tension] = coa.tether.pulsatingTetherAccel(time, ...
    %       state_1, state_2, eta, frame, reference, accel_fn)
    % States are [rho; v], where v = d(rho)/dt. eta is m2 / (m1 + m2); body 1
    % takes the fraction eta of the correction and body 2 the rest, so the
    % mass-weighted acceleration is unchanged. The callback
    % a = accel_fn(time, state) returns
    % d^2(rho)/dt^2; when Jacobians are requested it must also return
    % 3-by-3 position and velocity partials at fixed time.
    %
    % frame fields: separation, separation_rate, separation_accel (other
    % fields are ignored). reference fields: length, rate, acceleration, stiffness,
    % damping. All frame and reference quantities use consistent physical or
    % fixed-scaled length/time units, with reference values at this epoch.
    % Outputs are [a1; a2], its 6-by-6 partials with respect to [rho1; rho2]
    % and [v1; v2], and signed relative acceleration tension. Tension is not
    % clipped: it is positive for a pull and negative for a push.
    %   Implements eq:pf-tether-geometry, eq:pf-radial-identity,
    %   eq:pf-pulsating-radial-target, eq:pf-tension, eq:pf-corrected-accelerations,
    %   eq:pf-rate-partials, eq:pf-curvature-partials, eq:pf-effective-gains,
    %   eq:pf-target-partials, eq:pf-tension-geometry-partials, eq:pf-tension-partials,
    %   eq:pf-correction-partials, eq:pf-endpoint-jacobians
    %   (docs/derivations/pulsating_filter.tex).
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

    % The tether model interface: endpoint states plus the frame and law.
    %| pragma Justify(metric, "parameters", "tether model interface");

    validateattributes(frame.separation_accel, {'double'}, ...
                       {'real', 'finite', 'scalar'}, ...
                       mfilename, 'frame.separation_accel');
    L = frame.separation;
    L_dot = frame.separation_rate;
    L_ddot = frame.separation_accel;

    % Desired dimensional length acceleration, converted to the pulsating
    % length: L * ell_ddot = desired - L_ddot * ell - 2 L_dot ell_dot.
    relative = state_2 - state_1;
    target = @coa.tether.radialTarget;
    [desired, ~, ~, ell, direction, ell_rate] = ...
        target(relative, L, L_dot, reference.length, reference.rate, ...
               reference.acceleration, reference.stiffness, reference.damping);
    desired_pulsating = (desired - L_ddot * ell - 2 * L_dot * ell_rate) / L;

    % Centripetal part of ell_ddot: (|w|^2 - ell_dot^2) / ell.
    w = relative(4:6);
    curvature = (dot(w, w) - ell_rate^2) / ell;

    % The tension is the radial relative acceleration the tether must remove
    % so that ell_ddot = direction' (a2 - a1) + curvature hits the target.
    free = freeAccelerations(time, state_1, state_2, accel_fn, nargout > 1);
    relative_accel = free.a2 - free.a1;
    tension = dot(direction, relative_accel) + curvature - desired_pulsating;
    correction = tension * direction;
    acceleration = [free.a1 + eta * correction; free.a2 - (1 - eta) * correction];

    if nargout > 1
        geometry = struct('direction', direction, 'ell', ell, 'ell_rate', ell_rate, ...
                          'w', w, 'curvature', curvature, ...
                          'relative_accel', relative_accel, 'tension', tension);
        [da_dp, da_du] = correctionJacobians(geometry, free, frame, reference, eta);
    end
end

function free = freeAccelerations(time, state_1, state_2, accel_fn, with_jacobians)
    % Each body's free acceleration from accel_fn, checked; with_jacobians
    % also returns and checks its 3-by-3 position (_dp) and velocity (_du)
    % partials.
    if with_jacobians
        [free.a1, free.a1_dp, free.a1_du] = accel_fn(time, state_1);
        [free.a2, free.a2_dp, free.a2_du] = accel_fn(time, state_2);
    else
        free.a1 = accel_fn(time, state_1);
        free.a2 = accel_fn(time, state_2);
    end
    validateattributes(free.a1, {'double'}, {'real', 'finite', 'size', [3, 1]}, ...
                       mfilename, 'body 1 free acceleration');
    validateattributes(free.a2, {'double'}, {'real', 'finite', 'size', [3, 1]}, ...
                       mfilename, 'body 2 free acceleration');
    if ~with_jacobians
        return
    end
    jacobians = {'a1_dp', 'body 1 position Jacobian'
                 'a2_dp', 'body 2 position Jacobian'
                 'a1_du', 'body 1 velocity Jacobian'
                 'a2_du', 'body 2 velocity Jacobian'};
    for k = 1:size(jacobians, 1)
        validateattributes(free.(jacobians{k, 1}), {'double'}, ...
                           {'real', 'finite', 'size', [3, 3]}, ...
                           mfilename, jacobians{k, 2});
    end
end

function [da_dp, da_du] = correctionJacobians(geometry, free, frame, reference, eta)
    % The 6-by-6 partials of [a1; a2] with respect to [rho1; rho2] and
    % [v1; v2], from the tether geometry, the free-acceleration Jacobians
    % and the frame and reference law.
    direction = geometry.direction;
    ell = geometry.ell;
    ell_rate = geometry.ell_rate;
    w = geometry.w;
    curvature = geometry.curvature;
    L = frame.separation;
    L_dot = frame.separation_rate;
    L_ddot = frame.separation_accel;

    % Partials of ell_dot and of the tension with respect to the
    % relative position d and velocity w; transverse projects out the
    % line of sight.
    transverse = eye(3) - direction * direction';
    rate_dd = (transverse * w)' / ell;
    % Fixed-time derivatives of the transformed radial target.
    stiffness_eff = (reference.stiffness * L + reference.damping * L_dot + ...
                     L_ddot) / L;
    damping_eff = (reference.damping * L + 2 * L_dot) / L;
    tension_dd = (transverse * geometry.relative_accel)' / ell + ...
                 (damping_eff - 2 * ell_rate / ell) * rate_dd + ...
                 (stiffness_eff - curvature / ell) * direction';
    tension_dw = 2 * (w - ell_rate * direction)' / ell + ...
                 damping_eff * direction';

    % Body 1 enters d and w with a minus sign; each body's free
    % acceleration adds its own Jacobian.
    tension_dp1 = -tension_dd - direction' * free.a1_dp;
    tension_dp2 = tension_dd + direction' * free.a2_dp;
    tension_du1 = -tension_dw - direction' * free.a1_du;
    tension_du2 = tension_dw + direction' * free.a2_du;

    % Moving an endpoint also turns the line of sight, which rotates the
    % correction: d(direction)/dd = transverse / ell.
    turning = geometry.tension * transverse / ell;
    correction_dp1 = direction * tension_dp1 - turning;
    correction_dp2 = direction * tension_dp2 + turning;
    correction_du1 = direction * tension_du1;
    correction_du2 = direction * tension_du2;

    % Split the correction between the bodies as in the acceleration.
    comp = 1 - eta;
    da_dp = [free.a1_dp + eta * correction_dp1, eta * correction_dp2; ...
             -comp * correction_dp1, free.a2_dp - comp * correction_dp2];
    da_du = [free.a1_du + eta * correction_du1, eta * correction_du2; ...
             -comp * correction_du1, free.a2_du - comp * correction_du2];
end
