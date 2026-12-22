% Copyright (c) 2026 Andrew Binder

function [derivative, state, covariance] = ...
        informationRhs(time, packed, record, dynamics, measurement_model)
    % INFORMATIONRHS Robust information form of the extended Kalman-Bucy filter.
    %   derivative = coa.filter.kalmanBucy.informationRhs(time, packed, record, ...
    %       dynamics, measurement_model)
    %   returns the rate of packed = [eta; I(:)], with I = P^-1 the information
    %   matrix and eta = I x-hat - H' R^-1 z~ the robust information state.
    %   For constant H and R (eq:kb-information, eq:kb-information-robust):
    %       I-dot   = -I F - F' I - I W I + H' R^-1 H
    %       y       = eta + H' R^-1 z~(t),   x-hat = I^-1 y
    %       eta-dot = -(F' + I W) y + I (f - F x-hat)
    %                 + H' R^-1 [H x-hat - h(x-hat) + c(t)]
    %   with record and c(t) as in coa.filter.kalmanBucy.robustRhs. The
    %   measurement adds information at the constant rate H' R^-1 H, so a
    %   large prior (small I) is not stiff in this form; stiffness instead
    %   grows with I W.
    %
    %   [derivative, state, covariance] = coa.filter.kalmanBucy.informationRhs(___)
    %   also returns x-hat and the symmetrized P = I^-1 at time.
    %
    %   Inputs are as in coa.filter.kalmanBucy.robustRhs, except packed holds
    %   [eta; I(:)] with I symmetric positive definite. H and R must be
    %   constant.
    %
    %   Implements eq:kb-information, eq:kb-information-robust
    %   (docs/derivations/ekf_equations.tex).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        packed (:, 1) double {mustBeReal, mustBeFinite}
        record (1, 1) function_handle
        dynamics (1, 1) function_handle
        measurement_model (1, 1) function_handle
    end
    %| pragma Justify(metric, "parameters", "ODE right-hand side");

    % packed holds n + n^2 entries.
    n = round((sqrt(1 + 4 * numel(packed)) - 1) / 2);
    if n + n^2 ~= numel(packed)
        error('coa:filter:kalmanBucy:SizeMismatch', ...
              'packed must hold n + n^2 entries, [eta; I(:)].');
    end
    robust_state = packed(1:n);
    information = reshape(packed(n + 1:end), n, n);
    information = (information + information') / 2;

    % Measurement information H' R^-1 H and the record term H' R^-1 z~.
    [~, measurement_jacobian, noise_density] = measurement_model(robust_state);
    weighted_jacobian = (noise_density \ measurement_jacobian)';
    [offset_record, reference_rate] = record(time);
    information_state = robust_state + weighted_jacobian * offset_record;
    state = information \ information_state;

    [state_rate, jacobian, process_density] = dynamics(time, state);
    coa.filter.kalmanBucy.internal.checkSizes(state, information, jacobian, ...
                                              process_density, ...
                                              measurement_jacobian, noise_density);
    [predicted, ~, ~] = measurement_model(state);

    % Information rate: transport, process-noise loss, measurement gain.
    information_rate = -information * jacobian - jacobian' * information - ...
                       information * process_density * information + ...
                       weighted_jacobian * measurement_jacobian;
    information_rate = (information_rate + information_rate') / 2;

    robust_rate = -(jacobian' + information * process_density) * information_state + ...
                  information * (state_rate - jacobian * state) + ...
                  weighted_jacobian * (measurement_jacobian * state - predicted + ...
                                       reference_rate);
    derivative = [robust_rate; information_rate(:)];
    if nargout > 2
        covariance = inv(information);
        covariance = (covariance + covariance') / 2;
    end
end
