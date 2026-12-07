% Copyright (c) 2026 Andrew Binder

function derivative = ...
        propagate(time, packed, eta, frame, ...
                  reference, accel_fn, process_noise)
    % PROPAGATE Propagate pulsating state and covariance.
    % packed is [state; P(:)] and frame uses fixed-scaled solver units.
    % process_noise PSDs are in fixed-scaled units per solver time, including
    % common_acceleration_psd for equal acceleration of the tether endpoints.
    %   Implements eq:pf-covariance-propagation, eq:pf-covariance-propagation-physical
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        packed (342, 1) double {mustBeReal, mustBeFinite}
        eta (1, 1) double {mustBeReal, mustBeFinite, ...
                           mustBeGreaterThan(eta, 0), mustBeLessThan(eta, 1)}
        frame (1, 1) struct
        reference (1, 1) struct
        accel_fn (1, 1) function_handle
        process_noise (1, 1) struct
    end
    validateattributes(process_noise.common_acceleration_psd, {'double'}, ...
                       {'scalar', 'real', 'finite', 'nonnegative'}, ...
                       mfilename, 'common_acceleration_psd');
    state = packed(1:18);
    rhs = @coa.tether.threeBodyRhs;
    [state_dot, F] = rhs(time, state, eta, frame, reference, accel_fn);
    W = coa.filter.processNoise(state, eta, process_noise);
    J = coa.frame.pulsatingThreeBodyJacobian(frame.separation, ...
                                             frame.separation_rate);
    W = (J \ W) / J';
    P = reshape(packed(19:end), 18, 18);
    P_dot = F * P + P * F' + W;
    derivative = [state_dot; P_dot(:)];
end
