% Copyright (c) 2026 Andrew Binder

function [derivative, state, covariance] = ...
        hamiltonianRhs(time, packed, record, dynamics, measurement_model)
    % HAMILTONIANRHS Robust Kalman-Bucy filter in linear-fractional form.
    %   derivative = coa.filter.kalmanBucy.hamiltonianRhs(time, packed, record, ...
    %       dynamics, measurement_model)
    %   returns the rate of packed = [xi; X(:); Y(:)], where P = Y X^-1 and
    %   xi = x-hat - K z~ is the robust state of coa.filter.kalmanBucy.robustRhs.
    %   X and Y obey the linear system (eq:kb-hamiltonian; Davison and Maki
    %   1973)
    %       X-dot = -F' X + H' R^-1 H Y
    %       Y-dot =  W  X + F Y,
    %   which turns the quadratic Riccati equation (eq:riccati) into a linear
    %   one. Its rates are the eigenvalues of the Hamiltonian matrix, which do
    %   not depend on P, so a large prior does not make it stiff. X grows
    %   exponentially over long spans, so callers restart with X = I and
    %   Y = P now and then (coa.filter.kalmanBucy.runFilter does so at every
    %   breakpoint).
    %
    %   [derivative, state, covariance] = coa.filter.kalmanBucy.hamiltonianRhs(___)
    %   also returns the estimate x-hat and the symmetrized P at time.
    %
    %   Inputs:
    %     time               Scalar time, in the unit dynamics expects.
    %     packed             (n + 2 n^2)-by-1 [xi; X(:); Y(:)].
    %     record, dynamics, measurement_model
    %                        As in coa.filter.kalmanBucy.robustRhs (H and R
    %                        constant, R a power spectral density).
    %
    %   Implements eq:kb-hamiltonian, eq:kb-robust, eq:riccati
    %   (docs/derivations/ekf_equations.tex).
    arguments
        time (1, 1) double {mustBeReal, mustBeFinite}
        packed (:, 1) double {mustBeReal, mustBeFinite}
        record (1, 1) function_handle
        dynamics (1, 1) function_handle
        measurement_model (1, 1) function_handle
    end
    %| pragma Justify(metric, "parameters", "ODE right-hand side");

    % packed holds n + 2 n^2 entries.
    n = round((sqrt(1 + 8 * numel(packed)) - 1) / 4);
    if n + 2 * n^2 ~= numel(packed)
        error('coa:filter:kalmanBucy:SizeMismatch', ...
              'packed must hold n + 2 n^2 entries, [xi; X(:); Y(:)].');
    end
    robust_state = packed(1:n);
    denominator = reshape(packed(n + 1:n + n^2), n, n);
    numerator = reshape(packed(n + n^2 + 1:end), n, n);
    covariance = numerator / denominator;
    covariance = (covariance + covariance') / 2;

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

    % The linear system; H' R^-1 H is the measurement information rate.
    information_rate = measurement_jacobian' * (noise_density \ measurement_jacobian);
    denominator_rate = -jacobian' * denominator + information_rate * numerator;
    numerator_rate = process_density * denominator + jacobian * numerator;

    % The robust state needs K-dot = P-dot H' R^-1, with P-dot from eq:riccati.
    covariance_rate = jacobian * covariance + covariance * jacobian' + ...
                      process_density - covariance * information_rate * covariance;
    gain_rate = (noise_density \ (measurement_jacobian * covariance_rate))';
    robust_rate = state_rate - gain * (predicted - reference_rate) - ...
                  gain_rate * offset_record;
    derivative = [robust_rate; denominator_rate(:); numerator_rate(:)];
end
