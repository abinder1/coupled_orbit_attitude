% Copyright (c) 2026 Andrew Binder

function [measurement, jacobian, covariance] = ...
        pulsatingMeasurementModels(state, rotating_jacobian, sensors, meas_covs)
    % PULSATINGMEASUREMENTMODELS Evaluate fixed-scale sensors on a pulsating state.
    %   [measurement, jacobian, covariance] = ...
    %       coa.meas.pulsatingMeasurementModels(state, rotating_jacobian, ...
    %       sensors, meas_covs)
    % rotating_jacobian maps the 18-state to fixed-scale rotating coordinates
    % at the measurement epoch. sensors selects sensor groups by name, as in
    % coa.meas.models (default: all). Measurement values and
    % covariances keep the units of coa.meas.models; jacobian is with respect
    % to the pulsating state.
    %   Implements eq:pf-measurement-chain-rule, eq:pf-relative-scaled-state
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        state (18, 1) double {mustBeReal, mustBeFinite}
        rotating_jacobian (18, 18) double {mustBeReal, mustBeFinite}
        sensors string = coa.meas.sensorNames()
        meas_covs (1, 1) struct = struct()
    end

    % The map to rotating coordinates is linear at a fixed epoch, so the
    % chain rule multiplies by the same matrix.
    rotating = rotating_jacobian * state;
    if nargout > 2
        [measurement, jacobian, covariance] = ...
            coa.meas.models(rotating, sensors, meas_covs);
        jacobian = jacobian * rotating_jacobian;
    elseif nargout > 1
        [measurement, jacobian] = coa.meas.models(rotating, sensors);
        jacobian = jacobian * rotating_jacobian;
    else
        measurement = coa.meas.models(rotating, sensors);
    end
end
