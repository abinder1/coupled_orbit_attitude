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
        frame (1, 1) struct
        reference (1, 1) struct
        accel_fn (1, 1) function_handle
    end
    % An ODE right-hand side: (time, state) plus the model it is bound to.
    %| pragma Justify(metric, "parameters", "ODE right-hand side");

    x1 = state(coa.util.bodyRows(1));
    x2 = state(coa.util.bodyRows(2));
    x3 = state(coa.util.bodyRows(3));

    if nargout > 1
        [tether, tether_dp, tether_du] = ...
            coa.tether.pulsatingTetherAccel(time, x1, x2, eta, frame, ...
                                            reference, accel_fn);
        [a3, a3_dp, a3_du] = accel_fn(time, x3);
    else
        tether = coa.tether.pulsatingTetherAccel(time, x1, x2, eta, ...
                                                 frame, reference, accel_fn);
        a3 = accel_fn(time, x3);
    end
    validateattributes(a3, {'double'}, {'real', 'finite', 'size', [3, 1]}, ...
                       mfilename, 'body 3 free acceleration');

    % Accelerations follow the state order: tethered bodies 1-2, then body 3.
    derivative = [state(coa.util.velocityRows()); tether; a3];
    if nargout > 1
        validateattributes(a3_dp, {'double'}, {'real', 'finite', 'size', [3, 3]}, ...
                           mfilename, 'body 3 position Jacobian');
        validateattributes(a3_du, {'double'}, {'real', 'finite', 'size', [3, 3]}, ...
                           mfilename, 'body 3 velocity Jacobian');

        % d(velocities)/d(velocities) = I; the acceleration rows are
        % block-diagonal because body 3 does not see the tether.
        jacobian = [zeros(9), eye(9); ...
                    blkdiag(tether_dp, a3_dp), blkdiag(tether_du, a3_du)];
    end
end
