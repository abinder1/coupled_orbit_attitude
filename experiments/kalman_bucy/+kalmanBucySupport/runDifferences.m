% Copyright (c) 2026 Andrew Binder

function [position_error, covariance_error, min_eigenvalue, final_error_m] = ...
        runDifferences(states, covariances, reference, meters)
    % RUNDIFFERENCES How far one run is from the reference.
    % Largest position difference in units of the reference 1-sigma (per
    % component, over all outputs), the position difference at the last
    % output [m], the largest relative Frobenius covariance difference, and
    % the smallest eigenvalue ratio of P.
    %| pragma Justify(metric, "parameters", "four error measures");
    position_error = 0;
    covariance_error = 0;
    min_eigenvalue = Inf;
    for k = 1:size(covariances, 3)
        expected = reference.covariances(:, :, k);
        sigma = sqrt(diag(expected(1:9, 1:9)));
        position_error = max(position_error, ...
                             max(abs(states(1:9, k) - reference.states(1:9, k)) ./ ...
                                 sigma));
        covariance_error = max(covariance_error, ...
                               norm(covariances(:, :, k) - expected, 'fro') / ...
                               norm(expected, 'fro'));
        eigenvalues = eig((covariances(:, :, k) + covariances(:, :, k)') / 2);
        min_eigenvalue = min(min_eigenvalue, min(eigenvalues) / max(eigenvalues));
    end
    final_error_m = norm(states(1:9, end) - reference.states(1:9, end)) * meters;
end
