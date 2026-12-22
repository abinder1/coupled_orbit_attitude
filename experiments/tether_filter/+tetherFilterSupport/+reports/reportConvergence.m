% Copyright (c) 2026 Andrew Binder

function reportConvergence(monte_carlo, config)
    % REPORTCONVERGENCE Print how many iterated EKF updates did not converge.
    %   tetherFilterSupport.reports.reportConvergence(monte_carlo, config)
    % counts the updates of every Monte Carlo run that used all
    % config.ekf_iterations without meeting coa.filter.ekfUpdate's stopping
    % test. Prints nothing for the ordinary EKF (one iteration), which has none.
    if config.ekf_iterations == 1
        return
    end
    converged = monte_carlo.converged;
    fprintf('\nIterated EKF: %d of %d updates did not converge in %d iterations\n', ...
            nnz(~converged), numel(converged), config.ekf_iterations);
end
