% Copyright (c) 2026 Andrew Binder

function [uncorrected, critical, index] = selectedRuns(config, runs)
    % SELECTEDRUNS Runs for the Ldot drawn in single-case panels.
    %   [uncorrected, critical, index] = selectedRuns(config, runs)
    index = find(config.length_rate_values_mps == config.plot_length_rate_mps, 1);
    uncorrected = runs.uncorrected{index};
    critical = runs.critical{index};
end
