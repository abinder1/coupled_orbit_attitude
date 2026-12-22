% Copyright (c) 2026 Andrew Binder

function reportAnees(monte_carlo, options)
    % REPORTANEES Summarize ANEES against its acceptance region for each block.
    %   tetherFilterDemoSupport.reports.reportAnees(monte_carlo, options)
    fprintf('\nANEES over %d full-EKF Monte Carlo runs (%.0f%% region)\n', ...
            monte_carlo.run_count, 100 * options.nees_confidence);
    fprintf('%-20s %5s  %9s  %-19s  %s\n', 'Block', 'dof', 'Mean ANEES', ...
            'Acceptance region', 'Steps inside');

    for b = 1:numel(monte_carlo.blocks)
        anees = monte_carlo.anees(:, b);
        lower = monte_carlo.bounds.lower(b);
        upper = monte_carlo.bounds.upper(b);

        % Fraction of update times whose ANEES is inside the region.
        inside = mean(anees >= lower & anees <= upper);
        fprintf('%-20s %5d  %9.3g  [%7.3g, %7.3g]  %5.1f%%\n', ...
                monte_carlo.blocks(b).name, monte_carlo.blocks(b).dof, ...
                mean(anees), lower, upper, 100 * inside);
    end
end
