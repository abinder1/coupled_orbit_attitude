% Copyright (c) 2026 Andrew Binder

function apogees = lunarApogees(moon_query, window_et)
    % LUNARAPOGEES The Moon's farthest points from Earth in a time window.
    %   apogees = gnssL1Support.lunarApogees(moon_query, window_et) samples
    %   the Earth-Moon distance every hour and returns its local maxima, so
    %   each epoch is good to half an hour.
    %
    %   Args:
    %     moon_query: function of one epoch [s, TDB past J2000] giving the
    %       Moon's position from Earth, 3-by-1 or more columns with the
    %       position first [km], as emframe.de440.prepareScalar(ephemeris,
    %       301, 399, window_et, 0) returns.
    %     window_et: 1-by-2 start and end of the window [s, TDB past J2000].
    %
    %   Returns:
    %     apogees: struct with
    %       epochs_et    1-by-A apogee epochs [s, TDB past J2000]
    %       distance_km  1-by-A Earth-Moon distance there [km]
    arguments
        moon_query (1, 1) function_handle
        window_et (1, 2) double {mustBeFinite}
    end

    SAMPLE_STEP_S = 3600;
    epochs_et = window_et(1):SAMPLE_STEP_S:window_et(2);
    distance_km = zeros(size(epochs_et));
    for k = 1:numel(epochs_et)
        moon = moon_query(epochs_et(k));
        distance_km(k) = norm(moon(:, 1));
    end

    % A maximum at the window's edge may lie outside it, so only interior ones.
    is_apogee = islocalmax(distance_km);
    apogees.epochs_et = epochs_et(is_apogee);
    apogees.distance_km = distance_km(is_apogee);
end
