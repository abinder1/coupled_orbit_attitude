% Copyright (c) 2026 Andrew Binder

function window = simulateWindow(start_et, duration_s, step_s, config_path)
    % SIMULATEWINDOW GNSS satellites, the L1 receiver and visibility over a window.
    %   window = gnssL1Support.simulateWindow(start_et, duration_s, step_s,
    %   config_path) samples the window (gnssL1Support.sampleEpochs),
    %   propagates the saved CelesTrak snapshot to those epochs, places the
    %   receiver at L1 (gnssL1Support.l1Receiver, DE440 loaded for the
    %   window) and decides which satellites it can track
    %   (gnssL1Support.link.trackable).
    %
    %   Args:
    %     start_et: first epoch, TDB seconds past J2000 [s].
    %     duration_s: window length; the last sample is one step before
    %       its end [s].
    %     step_s: sample spacing [s].
    %     config_path: local config (coa.sim.ephemerisConfigPath) naming
    %       the DE440 files and GNSS_PATTERNS_ROOT. Mice must be loaded
    %       (gnssL1Support.elements.loadSpice).
    %
    %   Returns:
    %     window: struct with epochs_et (1-by-T), element_snapshot (the
    %       snapshot folder's name), elements (the snapshot read),
    %       satellites_km (3-by-T-by-N, J2000), receiver (l1Receiver),
    %       geometry (link.signalGeometry), types (N-by-1), patterns
    %       (patterns.forTypes) and visibility (link.trackable).
    arguments
        start_et (1, 1) double {mustBeFinite}
        duration_s (1, 1) double {mustBePositive}
        step_s (1, 1) double {mustBePositive}
        config_path (1, 1) string
    end

    SNAPSHOT = "celestrak_20261229";
    root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
    data_folder = fullfile(root, 'data', 'gnss_l1');

    % Satellites at every sample.
    window.epochs_et = gnssL1Support.sampleEpochs(start_et, duration_s, step_s);
    window.element_snapshot = SNAPSHOT;
    window.elements = gnssL1Support.elements.read(fullfile(data_folder, SNAPSHOT));
    window.satellites_km = gnssL1Support.elements.propagate(window.elements, ...
                                                            window.epochs_et);

    % The receiver at L1, placed with DE440 loaded for this window.
    config = coa.sim.ScenarioConfig('ephemeris_start_et', start_et, ...
                                    'duration_s', duration_s);
    parameters = coa.sim.loadEphemeris(config, config_path);
    window.receiver = gnssL1Support.l1Receiver(window.epochs_et, parameters);

    % Which signals can be tracked.
    window.geometry = gnssL1Support.link.signalGeometry(window.receiver.receiver_km, ...
                                                        window.satellites_km);
    window.types = gnssL1Support.patterns.transmitterTypes(window.elements);
    settings = emframe.de440.readSettings(config_path, "GNSS_PATTERNS_ROOT");
    grap_folder = fullfile(settings.GNSS_PATTERNS_ROOT, 'galileo');
    gps_csv = fullfile(data_folder, 'gps_iii_svn79_l1_directivity.csv');
    window.patterns = gnssL1Support.patterns.forTypes(grap_folder, gps_csv);
    window.visibility = gnssL1Support.link.trackable(window.geometry, window.types, ...
                                                     window.patterns);
end
