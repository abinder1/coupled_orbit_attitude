% Copyright (c) 2026 Andrew Binder

function [derivative, jacobian] = ...
        threeBodyRhs(time, state, eta, frame, reference, accel_fn)
    % THREEBODYRHS State-only tethered pulsating dynamics.
    %   [derivative, jacobian] = coa.tether.threeBodyRhs(time, state, eta, ...
    %       frame, reference, accel_fn)
    % state is [rho1; rho2; rho3; v1; v2; v3], with v = d(rho)/dt.
    % time, frame, and reference use consistent physical or scaled units.
    % accel_fn returns d^2(rho)/dt^2. eta, frame and reference are as in
    % coa.tether.pulsatingTetherAccel.
    % Bodies 1 and 2 are tethered; body 3 is free. The optional Jacobian is
    % with respect to the complete state at fixed time.
    %   Implements eq:pf-state-derivative, eq:pf-state-jacobian
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        state (18, 1) double {mustBeReal, mustBeFinite}
        eta (1, 1) double {mustBeReal, mustBeFinite, ...
                           mustBeGreaterThanOrEqual(eta, 0), ...
                           mustBeLessThanOrEqual(eta, 1)}
        frame (1, 1) struct {coa.validate.mustBeTetherFrame}
        reference (1, 1) struct {coa.validate.mustBeRadialReference}
        accel_fn (1, 1) function_handle
    end
    % An ODE right-hand side: (time, state) plus the model it is bound to.
    %| pragma Justify(metric, "parameters", "ODE right-hand side");

    [positions, velocities] = coa.util.splitState(state);

    % Forward only the requested outputs, so callbacks without Jacobians work.
    with_jacobian = nargout > 1;
    free = coa.tether.internal.freeAccelerations(time, [positions; velocities], ...
                                                 accel_fn, with_jacobian);
    rates = @coa.tether.internal.threeBodyRates;
    if with_jacobian
        [derivative, jacobian] = rates(state, eta, frame, reference, free);
    else
        derivative = rates(state, eta, frame, reference, free);
    end
end
