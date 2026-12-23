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
        frame (1, 1) struct {coa.validate.mustBeTetherFrame}
        reference (1, 1) struct {coa.validate.mustBeRadialReference}
        accel_fn (1, 1) function_handle
    end

    % The tether model interface: endpoint states plus the frame and law.
    %| pragma Justify(metric, "parameters", "tether model interface");

    % Forward only the requested outputs, so callbacks without Jacobians work.
    with_jacobians = nargout > 1;
    free = coa.tether.internal.freeAccelerations(time, [state_1, state_2], ...
                                                 accel_fn, with_jacobians);
    relative = state_2 - state_1;
    inner = @coa.tether.internal.tetherAccelerations;
    if with_jacobians
        [acceleration, da_dp, da_du, tension] = ...
            inner(relative, eta, frame, reference, free);
    else
        acceleration = inner(relative, eta, frame, reference, free);
    end
end
