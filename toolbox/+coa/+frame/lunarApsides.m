% Copyright (c) 2026 Andrew Binder

function [perigee_times, apogee_times] = lunarApsides(parameters, time_window)
    % LUNARAPSIDES Find isolated lunar perigee and apogee crossings.
    %   [perigee_times, apogee_times] = coa.frame.lunarApsides(parameters,
    %   time_window) scans the inclusive ascending window in solver time.
    %   parameters.ephemeris.moon(t) supplies Moon-relative-to-Earth
    %   position, velocity and acceleration in its first three columns.
    %   The scan spacing is at most 0.5 day, converted using
    %   parameters.ephemeris.scales.time (seconds per solver unit); without
    %   scales the ephemeris time is interpreted as ET seconds.
    %   Both outputs are sorted 1-by-k rows of solver times; empty outputs
    %   mean no isolated crossings were detected. An apsis is a zero of the
    %   radial rate R'*V: perigee where it rises through zero, apogee where it
    %   falls. Exact window
    %   endpoints are classified by the derivative of R'*V. As with any
    %   sign-scan, multiple crossings within one grid interval may be missed.
    %   Implements eq:hh-apsides (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        parameters (1, 1) struct
        time_window (1, 2) double {mustBeReal, mustBeFinite}
    end

    if time_window(2) <= time_window(1)
        error('coa:frame:lunarApsides:InvalidWindow', ...
              'The time window must be strictly increasing.');
    end
    if ~isfield(parameters, 'ephemeris') || ...
            ~isstruct(parameters.ephemeris) || ~isscalar(parameters.ephemeris) || ...
            ~isfield(parameters.ephemeris, 'moon') || ...
            ~isa(parameters.ephemeris.moon, 'function_handle')
        error('coa:frame:lunarApsides:InvalidEphemeris', ...
              'parameters.ephemeris.moon must be a function handle.');
    end

    moon_fn = parameters.ephemeris.moon;
    times = scanGrid(time_window, ephemerisTimeScale(parameters.ephemeris));
    radial = zeros(size(times));
    for k = 1:numel(times)
        radial(k) = radialRate(moon_fn, times(k));
    end

    % Apsides between grid points, then any grid point exactly on one.
    [perigee_times, apogee_times] = refineCrossings(moon_fn, times, radial);
    [grid_perigees, grid_apogees] = classifyGridRoots(moon_fn, times, radial);
    perigee_times = sort([perigee_times, grid_perigees]);
    apogee_times = sort([apogee_times, grid_apogees]);
end

function time_scale = ephemerisTimeScale(ephemeris)
    % EPHEMERISTIMESCALE Seconds per solver time unit; 1 when unscaled (ET s).
    %   ephemeris.scales, when present, must be a scalar struct whose time
    %   field is a finite positive scalar.
    time_scale = 1;
    if isfield(ephemeris, 'scales')
        scales = ephemeris.scales;
        if ~isstruct(scales) || ~isscalar(scales) || ~isfield(scales, 'time')
            error('coa:frame:lunarApsides:InvalidScales', ...
                  'Ephemeris scales must contain a time scale in seconds.');
        end
        validateattributes(scales.time, {'double'}, ...
                           {'real', 'finite', 'scalar', 'positive'}, ...
                           mfilename, 'parameters.ephemeris.scales.time');
        time_scale = scales.time;
    end
end

function times = scanGrid(time_window, time_scale)
    % SCANGRID Evenly spaced scan times at most half a day apart.
    %   time_window is [start, stop] and time_scale is seconds per solver
    %   unit; times is a strictly increasing row in solver time.
    % Half a day is short against the ~27.5-day anomalistic month.
    half_day_s = coa.util.secondsPerDay() / 2;
    spacing = half_day_s / time_scale;
    span = time_window(2) - time_window(1);
    intervals = ceil(span / spacing);
    if ~isfinite(spacing) || spacing <= 0 || ~isfinite(intervals) || ...
            time_window(1) + spacing == time_window(1)
        error('coa:frame:lunarApsides:UnrepresentableGrid', ...
              'The half-day scan grid cannot be represented in solver time.');
    end
    times = linspace(time_window(1), time_window(2), max(1, intervals) + 1);
    if any(diff(times) <= 0)
        error('coa:frame:lunarApsides:UnrepresentableGrid', ...
              'The half-day scan grid cannot be represented in solver time.');
    end
end

function [perigee_times, apogee_times] = refineCrossings(moon_fn, times, radial)
    % REFINECROSSINGS Refine each strict sign change of radial with fzero.
    %   radial holds R'*V at times; a rise through zero is a perigee and a
    %   fall an apogee. Outputs are 1-by-k rows in scan order.
    perigee_times = zeros(1, 0);
    apogee_times = zeros(1, 0);
    for k = 1:numel(times) - 1
        if (radial(k) < 0 && radial(k + 1) > 0) || ...
                (radial(k) > 0 && radial(k + 1) < 0)
            [root, ~, exitflag] = ...
                fzero(@(time) radialRate(moon_fn, time), times(k:k + 1));
            if exitflag <= 0 || ~isfinite(root)
                error('coa:frame:lunarApsides:RootFailure', ...
                      'A lunar apsis root could not be refined.');
            end
            if radial(k) < 0
                perigee_times(end + 1) = root;
            else
                apogee_times(end + 1) = root;
            end
        end
    end
end

function [perigee_times, apogee_times] = classifyGridRoots(moon_fn, times, radial)
    % CLASSIFYGRIDROOTS Classify grid points that land exactly on a root.
    %   An interior point is classified by its neighbors' signs, a window
    %   endpoint by the analytic slope of R'*V. Outputs are 1-by-k rows.
    perigee_times = zeros(1, 0);
    apogee_times = zeros(1, 0);
    for k = find(radial == 0)
        if k == 1 || k == numel(times)
            [~, slope] = radialRate(moon_fn, times(k));
        elseif radial(k - 1) < 0 && radial(k + 1) > 0
            slope = 1;
        elseif radial(k - 1) > 0 && radial(k + 1) < 0
            slope = -1;
        else
            slope = 0;
        end
        if slope > 0
            perigee_times(end + 1) = times(k);
        elseif slope < 0
            apogee_times(end + 1) = times(k);
        end
    end
end

function [value, derivative] = radialRate(moon_fn, time)
    % R'*V and its time derivative V'*V + R'*A from the Moon query columns.
    relative = moon_fn(time);
    validateattributes(relative, {'double'}, {'real', 'finite', '2d', 'nrows', 3}, ...
                       mfilename, 'moon ephemeris');
    if size(relative, 2) < 3
        error('coa:frame:lunarApsides:InvalidEphemeris', ...
              'Moon ephemeris must include position, velocity and acceleration.');
    end

    position = relative(:, 1);
    velocity = relative(:, 2);
    value = position.' * velocity;
    derivative = velocity.' * velocity + position.' * relative(:, 3);
    if ~isfinite(value) || ~isfinite(derivative)
        error('coa:frame:lunarApsides:NonfiniteRadialRate', ...
              'Moon radial rate or its derivative is nonfinite.');
    end
end
