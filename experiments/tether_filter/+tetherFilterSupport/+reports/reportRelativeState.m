% Copyright (c) 2026 Andrew Binder

function reportRelativeState(monte_carlo, config)
    % REPORTRELATIVESTATE Print predicted and sample relative-state spread.
    %   tetherFilterSupport.reports.reportRelativeState(monte_carlo, config)
    % The relative state is expressed in the tether frame. The sample RMS is
    % about zero error, so it includes any mean error (bias) over the runs. A
    % ratio of it to the predicted sd above 1 means the filter is overconfident.
    import tetherFilterSupport.relativeStateDistribution
    for endpoint = monte_carlo.endpoints
        relative = relativeStateDistribution(endpoint, config);
        predicted = sqrt(diag(relative.covariance));
        sample = sqrt(mean(relative.errors.^2, 1))';

        fprintf('\nRelative state r3-r2, v3-v2 in tether frame at %s\n', ...
                endpoint.label);
        fprintf('Sample RMS is about zero error: it includes the mean error.\n');
        fprintf('%-8s %-6s  %12s  %12s  %s\n', 'Comp.', 'Unit', ...
                'Predicted sd', ...
                'Sample RMS', 'Ratio');
        for k = 1:6
            fprintf('%-8s %-6s  %12.4g  %12.4g  %5.2f\n', ...
                    char(erase(relative.names(k), {'\', '{', '}'})), ...
                    relative.units(k), predicted(k), sample(k), ...
                    sample(k) / predicted(k));
        end
    end
end
