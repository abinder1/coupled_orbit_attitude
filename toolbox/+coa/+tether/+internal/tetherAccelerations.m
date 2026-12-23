% Copyright (c) 2026 Andrew Binder

function [acceleration, da_dp, da_du, tension] = ...
        tetherAccelerations(relative, eta, frame, reference, free)
    % TETHERACCELERATIONS Tether correction of two bodies, inputs unchecked.
    %   [a, da_dp, da_du, tension] = coa.tether.internal.tetherAccelerations( ...
    %       relative, eta, frame, reference, free)
    % is coa.tether.pulsatingTetherAccel, which documents the other inputs and
    % the outputs, for callers that run it at every ODE step. relative is
    % [rho2 - rho1; v2 - v1]. free(1) and free(2) are the bodies' free
    % accelerations, already evaluated, from any gravity model: structs with
    % fields acceleration (3x1) and, when Jacobians are requested, da_dp and
    % da_dv (3x3), its partials with respect to rho and v.
    %   Implements eq:pf-tether-geometry, eq:pf-radial-identity,
    %   eq:pf-pulsating-radial-target, eq:pf-tension, eq:pf-corrected-accelerations,
    %   eq:pf-rate-partials, eq:pf-curvature-partials, eq:pf-effective-gains,
    %   eq:pf-target-partials, eq:pf-tension-geometry-partials, eq:pf-tension-partials,
    %   eq:pf-correction-partials, eq:pf-endpoint-jacobians
    %   (docs/derivations/pulsating_filter.tex).
    %| pragma Justify(metric, "parameters", "tether model interface");

    L = frame.separation;
    L_dot = frame.separation_rate;
    L_ddot = frame.separation_accel;

    % Desired dimensional length acceleration, converted to the pulsating
    % length: L * ell_ddot = desired - L_ddot * ell - 2 L_dot ell_dot.
    target = coa.tether.internal.radialLaw(relative, frame, reference);
    direction = target.direction;
    ell = target.pulsating_length;
    ell_rate = target.pulsating_rate;
    desired_pulsating = (target.desired_accel - L_ddot * ell - ...
                         2 * L_dot * ell_rate) / L;

    % Centripetal part of ell_ddot: (|w|^2 - ell_dot^2) / ell.
    w = relative(4:6);
    curvature = (dot(w, w) - ell_rate^2) / ell;

    % The tension is the radial relative acceleration the tether must remove
    % so that ell_ddot = direction' (a2 - a1) + curvature hits the target.
    relative_accel = free(2).acceleration - free(1).acceleration;
    tension = dot(direction, relative_accel) + curvature - desired_pulsating;
    correction = tension * direction;
    acceleration = [free(1).acceleration + eta * correction; ...
                    free(2).acceleration - (1 - eta) * correction];

    if nargout > 1
        geometry = struct('direction', direction, 'ell', ell, 'ell_rate', ell_rate, ...
                          'w', w, 'curvature', curvature, ...
                          'relative_accel', relative_accel, 'tension', tension);
        [da_dp, da_du] = correctionJacobians(geometry, free, frame, reference, eta);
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
    tension_dp1 = -tension_dd - direction' * free(1).da_dp;
    tension_dp2 = tension_dd + direction' * free(2).da_dp;
    tension_du1 = -tension_dw - direction' * free(1).da_dv;
    tension_du2 = tension_dw + direction' * free(2).da_dv;

    % Moving an endpoint also turns the line of sight, which rotates the
    % correction: d(direction)/dd = transverse / ell.
    turning = geometry.tension * transverse / ell;
    correction_dp1 = direction * tension_dp1 - turning;
    correction_dp2 = direction * tension_dp2 + turning;
    correction_du1 = direction * tension_du1;
    correction_du2 = direction * tension_du2;

    % Split the correction between the bodies as in the acceleration.
    comp = 1 - eta;
    da_dp = [free(1).da_dp + eta * correction_dp1, eta * correction_dp2; ...
             -comp * correction_dp1, free(2).da_dp - comp * correction_dp2];
    da_du = [free(1).da_dv + eta * correction_du1, eta * correction_du2; ...
             -comp * correction_du1, free(2).da_dv - comp * correction_du2];
end
