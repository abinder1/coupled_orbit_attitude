% Copyright (c) 2026 Andrew Binder

function epochs_et = sampleEpochs(start_et, duration_s, step_s)
    % SAMPLEEPOCHS Evenly spaced sample epochs covering a window.
    %   epochs_et = gnssL1Support.sampleEpochs(start_et, duration_s, step_s)
    %   returns start_et + step_s * (0:count - 1) with
    %   count = round(duration_s / step_s), so the last sample is one step
    %   before the window's end. A duration more than a millionth of a step
    %   from a whole number of steps is an error
    %   (gnssL1:sampleEpochs:NotWholeSteps): a colon range up to
    %   duration_s - step_s would drop or keep the last sample by chance,
    %   as it once dropped the last sample of a month whose length was
    %   taken as a difference of two ET values (TDB drifts against UTC).
    %
    %   Args:
    %     start_et: first epoch, TDB seconds past J2000 [s].
    %     duration_s: window length, close to a whole number of steps [s].
    %     step_s: sample spacing [s].
    %
    %   Returns:
    %     epochs_et: 1-by-count sample epochs [s].
    arguments
        start_et (1, 1) double {mustBeFinite}
        duration_s (1, 1) double {mustBePositive}
        step_s (1, 1) double {mustBePositive}
    end
    % A millionth of a step: room for floating-point rounding in the
    % division, far below any part step a caller could mean.
    WHOLE_STEP_TOLERANCE = 1e-6;
    steps = duration_s / step_s;
    if abs(steps - round(steps)) > WHOLE_STEP_TOLERANCE
        error('gnssL1:sampleEpochs:NotWholeSteps', ...
              'The window, %.9g s, is not a whole number of %g s steps.', ...
              duration_s, step_s);
    end
    epochs_et = start_et + step_s * (0:round(steps) - 1);
end
