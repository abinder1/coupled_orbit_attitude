% Copyright (c) 2026 Andrew Binder

function [measurement, jacobian, covariance] = ...
        pulsatingMeasurementModels(state, rotating_jacobian, sensors, meas_covs)
    % PULSATINGMEASUREMENTMODELS Evaluate fixed-scale sensors on a pulsating state.
    % rotating_jacobian maps the 18-state to fixed-scale rotating coordinates
    % at the measurement epoch. sensors selects sensor groups by name, as in
    % coa.meas.measurementModels (default: all). Measurement values and
    % covariances keep the units of coa.meas.measurementModels.
    %   Implements eq:pf-measurement-chain-rule, eq:pf-relative-scaled-state
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        state (18, 1) double {mustBeReal, mustBeFinite}
        rotating_jacobian (18, 18) double {mustBeReal, mustBeFinite}
        sensors string = coa.meas.sensorNames()
        meas_covs (1, 1) struct = struct()
    end
    rotating = rotating_jacobian * state;
    if nargout > 2
        [measurement, jacobian, covariance] = ...
            coa.meas.measurementModels(rotating, sensors, meas_covs);
        jacobian = jacobian * rotating_jacobian;
    elseif nargout > 1
        [measurement, jacobian] = coa.meas.measurementModels(rotating, sensors);
        jacobian = jacobian * rotating_jacobian;
    else
        measurement = coa.meas.measurementModels(rotating, sensors);
    end
end
