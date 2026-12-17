% Copyright (c) 2026 Andrew Binder

function [parameters, start_time] = ...
        prepareEpochParameters(data, start_et, span_s, options)
    % PREPAREEPOCHPARAMETERS Prepare scaled DE440 dynamics around an epoch.
    %   [parameters, start_time] = ephemerisHaloSupport.prepareEpochParameters(
    %   data, start_et, span_s, options) includes the configured margin on both
    %   sides; start_time is the solver time corresponding to start_et.
    arguments
        data (1, 1) struct
        start_et (1, 1) double {mustBeReal, mustBeFinite}
        span_s (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        options (1, 1) struct
    end
    margin = options.epoch_margin_days * coa.util.secondsPerDay();
    window = [start_et - margin, start_et + span_s + margin];
    force = emframe.makeForceModel(emframe.de440.constants(data));
    scales = struct('length', options.length_scale, 'time', options.time_scale);
    [parameters, scales] = emframe.prepareScaledDynamics(data, window, force, scales);
    start_time = (start_et - scales.origin_et) / scales.time;
end
