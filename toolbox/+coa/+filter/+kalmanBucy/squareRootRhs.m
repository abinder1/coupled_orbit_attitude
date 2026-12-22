% Copyright (c) 2026 Andrew Binder

function [derivative, state, covariance] = ...
        squareRootRhs(time, packed, record, dynamics, measurement_model)
    % SQUAREROOTRHS Robust Kalman-Bucy filter with a square-root covariance.
    %   derivative = coa.filter.kalmanBucy.squareRootRhs(time, packed, record, ...
    %       dynamics, measurement_model)
    %   returns the rate of packed = [xi; S(:)], where P = S S' and
    %   xi = x-hat - K z~ is the robust state of coa.filter.kalmanBucy.robustRhs.
    %   The factor obeys (eq:kb-sqrt)
    %       S-dot = (F - P H' R^-1 H / 2) S + W S^-T / 2,
    %   whose product S-dot S' + S S-dot' is the Riccati rate (eq:riccati), so
    %   P = S S' stays symmetric and positive semidefinite by construction. S
    %   is a square root, not a triangular one: this choice adds no rotation
    %   term and needs no factorization inside the right-hand side, only a
    %   solve with S (S must stay invertible, which holds while P is
    %   positive definite).
    %
    %   [derivative, state, covariance] = coa.filter.kalmanBucy.squareRootRhs(___)
    %   also returns the estimate x-hat and P = S S' at time.
    %
    %   Inputs:
    %     time               Scalar time, in the unit dynamics expects.
    %     packed             (n + n^2)-by-1 [xi; S(:)].
    %     record, dynamics, measurement_model
    %                        As in coa.filter.kalmanBucy.robustRhs (H and R
    %                        constant, R a power spectral density).
    %
    %   Implements eq:kb-sqrt, eq:kb-robust, eq:riccati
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
              'packed must hold n + n^2 entries, [xi; S(:)].');
    end
    robust_state = packed(1:n);
    factor = reshape(packed(n + 1:end), n, n);
    covariance = factor * factor';

    % Recover the estimate as in the covariance form.
    [~, measurement_jacobian, noise_density] = measurement_model(robust_state);
    gain = (noise_density \ (measurement_jacobian * covariance))';
    [offset_record, reference_rate] = record(time);
    state = robust_state + gain * offset_record;

    [state_rate, jacobian, process_density] = dynamics(time, state);
    coa.filter.kalmanBucy.internal.checkSizes(state, covariance, jacobian, ...
                                              process_density, ...
                                              measurement_jacobian, noise_density);
    [predicted, ~, ~] = measurement_model(state);

    % Factor rate; W S^-T = (S \ W)' because W is symmetric.
    factor_rate = (jacobian - gain * measurement_jacobian / 2) * factor + ...
                  (factor \ process_density)' / 2;

    % The robust state needs K-dot = P-dot H' R^-1, with P-dot from the factor.
    covariance_rate = factor_rate * factor' + factor * factor_rate';
    gain_rate = (noise_density \ (measurement_jacobian * covariance_rate))';
    robust_rate = state_rate - gain * (predicted - reference_rate) - ...
                  gain_rate * offset_record;
    derivative = [robust_rate; factor_rate(:)];
end
