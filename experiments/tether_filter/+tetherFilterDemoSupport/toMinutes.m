% Copyright (c) 2026 Andrew Binder

function time_minutes = toMinutes(times, config)
    % TOMINUTES Solver times in minutes, for the filter demo's time axes.
    %   time_minutes = tetherFilterDemoSupport.toMinutes(times, config)
    %   converts nondimensional solver times with config.time_scale, the
    %   seconds per solver time unit.
    time_minutes = times * config.time_scale / coa.util.secondsPerMinute();
end
