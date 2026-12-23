% Copyright (c) 2026 Andrew Binder

function derivative = ...
        stateCovarianceRhs(time, packed, eta, frame, ...
                           reference, accel_fn, process_noise)
    % STATECOVARIANCERHS ODE right-hand side of the pulsating state and covariance.
    %   derivative = coa.filter.stateCovarianceRhs(time, packed, eta, ...
    %       frame, reference, accel_fn, process_noise)
    % packed is [state; P(:)] and frame uses fixed-scaled solver units.
    % eta, frame, reference and accel_fn are as in coa.tether.threeBodyRhs.
    % derivative is [state_dot; P_dot(:)], the 342x1 rate of packed.
    % process_noise PSDs are in fixed-scaled units per solver time, with the
    % fields coa.filter.processNoise requires.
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

    [state, P] = coa.filter.unpackStateCovariance(packed);
    rhs = @coa.tether.threeBodyRhs;
    [state_dot, F] = rhs(time, state, eta, frame, reference, accel_fn);

    noise = coa.filter.processNoise(state, eta, process_noise);
    P_dot = coa.filter.internal.covarianceRate(P, F, noise, frame.separation);
    derivative = [state_dot; P_dot(:)];
end
