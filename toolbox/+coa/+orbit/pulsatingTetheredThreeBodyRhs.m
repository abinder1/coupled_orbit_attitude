% Copyright (c) 2026 Andrew Binder

function derivative = ...
        pulsatingTetheredThreeBodyRhs(time, state, eta, frame, reference, accel_fn)
    % PULSATINGTETHEREDTHREEBODYRHS State-only tethered pulsating dynamics.
    % state is [rho1; rho2; rho3; u1; u2; u3], with u = d(rho)/d(lambda).
    % time, frame, and reference use consistent physical or scaled units.
    % frame.rate = d(lambda)/d(time); accel_fn returns d^2(rho)/d(lambda)^2.
    % Bodies 1 and 2 are tethered; body 3 is free. No covariance is propagated.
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

    x1 = [state(1:3); state(10:12)];
    x2 = [state(4:6); state(13:15)];
    x3 = [state(7:9); state(16:18)];
    tether = coa.orbit.pulsatingTetherAccel(time, x1, x2, eta, ...
                                            frame, reference, accel_fn);
    a3 = accel_fn(time, x3);
    validateattributes(a3, {'double'}, {'real', 'finite', 'size', [3, 1]}, ...
                       mfilename, 'body 3 free acceleration');
    derivative = frame.rate * [state(10:18); tether; a3];
end
