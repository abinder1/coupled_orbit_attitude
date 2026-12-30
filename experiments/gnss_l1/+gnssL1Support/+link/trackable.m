% Copyright (c) 2026 Andrew Binder

function visibility = trackable(geometry, transmitter_types, patterns)
    % TRACKABLE Which satellites the L1-point receiver can track at each sample.
    %   visibility = gnssL1Support.link.trackable(geometry, transmitter_types,
    %   patterns) decides, for every sample and satellite of geometry
    %   (gnssL1Support.link.signalGeometry, T-by-N arrays), whether the signal
    %   can be tracked, and its C/N0.
    %
    %   transmitter_types is an N-by-1 string naming each satellite's
    %   transmit pattern, a field of patterns. Each field of patterns holds
    %   off_boresight_deg (1-by-K, increasing) [deg] and eirp_dbw (1-by-K),
    %   the EIRP of the tracked signal component toward that angle [dBW];
    %   each must reach the body cut (error gnssL1:link:trackable:ShortPattern).
    %   The body cut and threshold come from gnssL1Support.studySettings.
    %
    %   A signal is trackable when all hold:
    %     - the line is not Earth-blocked (geometry.earth_blocked);
    %     - the receiver is inside the body cut, off boresight: Peters et al.
    %       2026 (sec. 2.1) drop signals within 10 deg of the satellite's
    %       horizontal, which interact with its body;
    %     - C/N0 (gnssL1Support.link.carrierToNoise) reaches the threshold, the
    %       unaided acquisition threshold of LuGRE, which flew to the Moon,
    %       and of NASA's NC3m (Parker et al. 2026, sec. 3; Peters et al.
    %       2026, Table 1). Both track down to 20 dB-Hz once acquired; the
    %       acquisition value is the conservative one.
    %   visibility holds T-by-N arrays cn0_dbhz [dB-Hz], NaN where the
    %   first two conditions fail, and is_trackable (logical).
    arguments
        geometry (1, 1) struct
        transmitter_types (:, 1) string
        patterns (1, 1) struct
    end

    settings = gnssL1Support.studySettings();

    satellite_count = size(geometry.range_km, 2);
    if numel(transmitter_types) ~= satellite_count
        error('gnssL1:link:trackable:SatelliteCount', ...
              'geometry has %d satellites but transmitter_types has %d.', ...
              satellite_count, numel(transmitter_types));
    end
    unknown = setdiff(transmitter_types, string(fieldnames(patterns)));
    if ~isempty(unknown)
        error('gnssL1:link:trackable:UnknownType', ...
              'No transmit pattern for: %s.', strjoin(unknown, ', '));
    end

    % Each pattern must reach the body cut, or interp1 would quietly give
    % NaN, and so no C/N0, for satellites in view.
    for type = string(fieldnames(patterns)).'
        if patterns.(type).off_boresight_deg(end) < settings.body_cut_deg
            error('gnssL1:link:trackable:ShortPattern', ...
                  'The %s pattern ends before %g deg.', type, settings.body_cut_deg);
        end
    end

    % EIRP toward the receiver, from each satellite's own pattern.
    eirp_dbw = nan(size(geometry.range_km));
    in_view = ~geometry.earth_blocked & ...
        geometry.off_boresight_deg < settings.body_cut_deg;
    for s = 1:satellite_count
        pattern = patterns.(transmitter_types(s));
        rows = in_view(:, s);
        eirp_dbw(rows, s) = interp1(pattern.off_boresight_deg, ...
                                    pattern.eirp_dbw, ...
                                    geometry.off_boresight_deg(rows, s));
    end

    visibility.cn0_dbhz = gnssL1Support.link.carrierToNoise(geometry.range_km, ...
                                                            eirp_dbw);
    visibility.is_trackable = visibility.cn0_dbhz >= settings.threshold_dbhz;
end
