% Copyright (c) 2026 Andrew Binder

function differences = runDifferences(states, covariances, reference, meters)
    % RUNDIFFERENCES How far one run is from the reference.
    %   differences = kalmanBucySupport.runDifferences(states, covariances, ...
    %       reference, meters)
    % states (18xN) and covariances (18x18xN) are one run's outputs in solver
    % units; reference is a struct with those two fields at the same times.
    % meters is metres per solver length unit. differences has fields
    %   position_sigma   Largest position difference over all outputs, per
    %                    component, in units of the reference 1-sigma.
    %   final_m          Position difference of all bodies at the last output,
    %                    as one norm [m].
    %   covariance       Largest relative Frobenius difference of P.
    %   min_eigenvalue   Smallest eigenvalue of P over its largest.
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
    differences = struct('position_sigma', position_error, ...
                         'final_m', final_error_m, ...
                         'covariance', covariance_error, ...
                         'min_eigenvalue', min_eigenvalue);
end
