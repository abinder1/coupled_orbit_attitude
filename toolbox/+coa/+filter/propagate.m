% Copyright (c) 2026 Andrew Binder

function derivative = ...
        propagate(time, packed, eta, frame, ...
                  reference, accel_fn, process_noise)
    % PROPAGATE Propagate pulsating state and covariance.
    %   derivative = coa.filter.propagate(time, packed, eta, frame, ...
    %       reference, accel_fn, process_noise)
    % packed is [state; P(:)] and frame uses fixed-scaled solver units.
    % eta, frame, reference and accel_fn are as in coa.tether.threeBodyRhs.
    % derivative is [state_dot; P_dot(:)], the 342x1 rate of packed.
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
    % An ODE right-hand side: (time, packed) plus the model it is bound to.
    %| pragma Justify(metric, "parameters", "ODE right-hand side");

    % Unlike coa.filter.processNoise, the common PSD is required here.
    validateattributes(process_noise.common_acceleration_psd, {'double'}, ...
                       {'scalar', 'real', 'finite', 'nonnegative'}, ...
                       mfilename, 'common_acceleration_psd');
    state = packed(1:18);
    rhs = @coa.tether.threeBodyRhs;
    [state_dot, F] = rhs(time, state, eta, frame, reference, accel_fn);

    % The noise is defined on the rotating state; J maps pulsating to rotating
    % at fixed time, so the pulsating noise is J^-1 W J^-T.
    W = coa.filter.processNoise(state, eta, process_noise);
    J = coa.frame.pulsatingThreeBodyJacobian(frame.separation, ...
                                             frame.separation_rate);
    W = (J \ W) / J';

    % Continuous Lyapunov equation for the covariance.
    P = reshape(packed(19:end), 18, 18);
    P_dot = F * P + P * F' + W;
    derivative = [state_dot; P_dot(:)];
end
