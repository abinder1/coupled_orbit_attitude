% Copyright (c) 2026 Andrew Binder

function grid = kalmanBucyStepGrid(times, step)
    % KALMANBUCYSTEPGRID Fixed-step grid through the output times.
    %   grid = coa.filter.internal.kalmanBucyStepGrid(times, step) returns
    %   times(1):step:times(end), with each point snapped to an output time
    %   within roundoff. Errors with coa:filter:kalmanBucy:StepGrid if an
    %   output time is not on the grid or the span is not a whole number of
    %   steps.
    arguments
        times (1, :) double {mustBeReal, mustBeFinite, mustBeNonempty}
        step (1, 1) double {mustBeReal, mustBePositive}
    end

    if any(diff(times) <= 0)
        error('coa:filter:kalmanBucy:StepGrid', 'times must increase.');
    end
    count = round((times(end) - times(1)) / step);
    grid = times(1) + (0:count) * step;
    slack = 1e-9 * max(1, max(abs(times))) + 1e-9 * step;
    if abs(grid(end) - times(end)) > slack
        error('coa:filter:kalmanBucy:StepGrid', ...
              'The span %g is not a whole number of steps %g.', ...
              times(end) - times(1), step);
    end

    % Snap grid points to the output times, so outputs land exactly.
    for time = times
        [gap, index] = min(abs(grid - time));
        if gap > slack
            error('coa:filter:kalmanBucy:StepGrid', ...
                  'Output time %g is not on the step grid.', time);
        end
        grid(index) = time;
    end
end
