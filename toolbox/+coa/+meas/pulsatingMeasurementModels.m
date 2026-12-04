% Copyright (c) 2026 Andrew Binder

function [measurement, jacobian, covariance] = ...
        pulsatingMeasurementModels(state, rotating_jacobian, mask, meas_covs)
    % PULSATINGMEASUREMENTMODELS Evaluate fixed-scale sensors on a pulsating state.
    % rotating_jacobian maps the 18-state to fixed-scale rotating coordinates
    % at the measurement epoch. Measurement values and covariances keep the
    % units of coa.meas.measurementModels.
    arguments
        state (18, 1) double {mustBeReal, mustBeFinite}
        rotating_jacobian (18, 18) double {mustBeReal, mustBeFinite}
        mask (1, 1) double {mustBeInteger, mustBeNonnegative}
        meas_covs (1, 1) struct = struct()
    end
    rotating = rotating_jacobian * state;
    if nargout > 2
        [measurement, jacobian, covariance] = ...
            coa.meas.measurementModels(rotating, mask, meas_covs);
        jacobian = jacobian * rotating_jacobian;
    elseif nargout > 1
        [measurement, jacobian] = coa.meas.measurementModels(rotating, mask);
        jacobian = jacobian * rotating_jacobian;
    else
        measurement = coa.meas.measurementModels(rotating, mask);
    end
end
