% Copyright (c) 2026 Andrew Binder
%
% CHECKVISIBILITYDAY One day of GNSS visibility at Earth-Moon L1, with checks.
%   Propagates the saved CelesTrak snapshot over 2027-01-01 at 5 min steps,
%   places the receiver at L1 through coa.frame.embInertialStates, and
%   decides which satellites it can track (gnssL1Support.trackable). It
%   prints a link budget worked term by term for one signal and saves three
%   figures to test_results/gnss_l1_check/: Earth blocking against the
%   1000 km mask, C/N0 against off-boresight angle with each pattern's
%   expected curve, and trackable satellites over the day.
%   checkTransmitPatterns draws the patterns themselves.
%   Needs EMFRAME_DE440_*, EMFRAME_MICE_ROOT, EMFRAME_LSK and
%   GNSS_PATTERNS_ROOT in the local config.

config_path = coa.sim.ephemerisConfigPath();
kernels = gnssL1Support.loadSpice(config_path);
settings = emframe.de440.readSettings(config_path, "GNSS_PATTERNS_ROOT");
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_folder = fullfile(root, 'test_results', 'gnss_l1_check');
if ~isfolder(out_folder)
    mkdir(out_folder);
end

%% Samples, satellites and the L1 receiver
STEP_S = 300;
DAY_S = 86400;
study = gnssL1Support.studySettings();
EARTH_RADIUS_KM = study.earth_radius_km;
MASK_RADIUS_KM = EARTH_RADIUS_KM + study.mask_height_km;
THRESHOLD_DBHZ = study.threshold_dbhz;

start_et = cspice_str2et('2027-01-01T00:00:00');
epochs_et = start_et + (0:STEP_S:DAY_S - STEP_S);
elements = gnssL1Support.readElements(fullfile(root, 'data', 'gnss_l1', ...
                                               'celestrak_20261229'));
satellites_km = gnssL1Support.propagateGnss(elements, epochs_et);

% L1 in the pulsating frame: x = 1 - mu - gamma, gamma the root of the
% collinear-point equation (Szebehely 1967), solved by Newton's method.
config = coa.sim.ScenarioConfig('ephemeris_start_et', start_et, 'duration_s', DAY_S);
parameters = coa.sim.loadEphemeris(config, config_path);
mu = coa.orbit.massRatioFromGm(parameters.force);
gamma = (mu / 3)^(1 / 3);
for k = 1:50
    f = gamma^5 - (3 - mu) * gamma^4 + (3 - 2 * mu) * gamma^3 - mu * gamma^2 + ...
        2 * mu * gamma - mu;
    df = 5 * gamma^4 - 4 * (3 - mu) * gamma^3 + 3 * (3 - 2 * mu) * gamma^2 - ...
        2 * mu * gamma + 2 * mu;
    gamma = gamma - f / df;
end
scales = parameters.ephemeris.scales;
tau = (epochs_et - scales.origin_et) / scales.time;
count = numel(epochs_et);
l1_rotating = repmat([1 - mu - gamma; zeros(5, 1)], 1, count);
earth_rotating = repmat([-mu; zeros(5, 1)], 1, count);
l1_inertial = coa.frame.embInertialStates(tau, l1_rotating, ...
                                          parameters);
earth_inertial = coa.frame.embInertialStates(tau, earth_rotating, ...
                                             parameters);
receiver_km = (l1_inertial(1:3, :) - earth_inertial(1:3, :)) * scales.length;
fprintf('mu %.9f, L1 at %.6f of the Earth-Moon distance from Earth.\n', mu, 1 - gamma);
fprintf('Receiver distance from Earth: %.0f to %.0f km.\n', ...
        min(vecnorm(receiver_km)), max(vecnorm(receiver_km)));

%% Visibility
geometry = gnssL1Support.signalGeometry(receiver_km, satellites_km);
types = gnssL1Support.transmitterTypes(elements);
grap_folder = fullfile(settings.GNSS_PATTERNS_ROOT, 'galileo');
patterns = gnssL1Support.transmitPatterns(grap_folder, ...
                                          fullfile(root, 'data', 'gnss_l1', ...
                                                   'gps_iii_svn79_l1_directivity.csv'));
visibility = gnssL1Support.trackable(geometry, types, patterns);

%% Check 1: one link budget worked term by term
[~, best] = max(visibility.cn0_dbhz(:));
[t, s] = ind2sub(size(visibility.cn0_dbhz), best);
eirp = interp1(patterns.(types(s)).off_boresight_deg, patterns.(types(s)).eirp_dbw, ...
               geometry.off_boresight_deg(t, s));
% The physical constants are restated here on purpose, so this check does
% not share carrierToNoise's; the receiver values come from studySettings.
loss = 20 * log10(4 * pi * geometry.range_km(t, s) * 1e3 / (299792458 / 1575.42e6));
noise = 10 * log10(1.380649e-23 * study.system_temperature_k);
fprintf('\nStrongest signal: %s (%s), sample %d\n', elements.name(s), types(s), t);
fprintf('  off boresight %.2f deg, range %.0f km\n', ...
        geometry.off_boresight_deg(t, s), ...
        geometry.range_km(t, s));
fprintf('  EIRP %.2f dBW - path loss %.2f dB + %g dBi - (%.2f dBW/Hz)\n', ...
        eirp, loss, study.receive_gain_dbi, noise);
fprintf('  = %.3f dB-Hz by hand, %.3f dB-Hz from carrierToNoise\n', ...
        eirp - loss + study.receive_gain_dbi - noise, visibility.cn0_dbhz(t, s));

%% Check 2: blocking against the mask, in Earth-L1 axis coordinates
axis_unit = receiver_km ./ vecnorm(receiver_km);
along_km = squeeze(sum(satellites_km .* axis_unit, 1));
perpendicular_km = squeeze(vecnorm(satellites_km - axis_unit .* ...
                                   reshape(along_km, 1, count, []), 2, 1));
blocked = geometry.earth_blocked;
% Lines converge on L1, distance D: a satellite behind Earth (along < 0) at
% perpendicular distance p passes Earth's center at p D / hypot(D - along, p)
% (similar triangles), so it is blocked when that is below the mask radius.
distance_km = vecnorm(receiver_km).';
miss_km = perpendicular_km .* distance_km ./ ...
    hypot(distance_km - along_km, perpendicular_km);
predicted = along_km < 0 & miss_km < MASK_RADIUS_KM;
fprintf('\nBlocked signals: %d of %d; the similar-triangle rule disagrees on %d.\n', ...
        nnz(blocked), numel(blocked), nnz(blocked ~= predicted));
cone_along_km = linspace(-50000, 0, 50);
cone_km = MASK_RADIUS_KM * (mean(distance_km) - cone_along_km) / mean(distance_km);

% Equal axes, so Earth and the orbit shells are circles. Each dot is one
% satellite at one sample, rotated about the Earth-L1 axis into this half
% plane; blocking is symmetric about that axis, so nothing is lost.
figure_blocking = figure('Visible', 'off', 'Position', [100 100 1100 700]);
theme(figure_blocking, 'light');
hold on;
turn = linspace(0, pi, 181);
fill(EARTH_RADIUS_KM * cos(turn), EARTH_RADIUS_KM * sin(turn), [0.75 0.85 1], ...
     'EdgeColor', [0.2 0.4 0.8], 'DisplayName', 'Earth (6378 km)');
plot(MASK_RADIUS_KM * cos(turn), MASK_RADIUS_KM * sin(turn), 'b--', ...
     'DisplayName', 'mask: 1000 km above Earth');
constellation_names = ["gps", "glonass", "galileo", "beidou"];
constellation_colors = lines(numel(constellation_names));
for c = 1:numel(constellation_names)
    members = elements.constellation == constellation_names(c);
    on_side = repmat(members.', count, 1);
    shell_km = median(vecnorm(satellites_km(:, 1, members), 2, 1));
    plot(shell_km * cos(turn), shell_km * sin(turn), ':', ...
         'Color', constellation_colors(c, :), ...
         'HandleVisibility', 'off');
    plot(along_km(on_side & ~blocked), perpendicular_km(on_side & ~blocked), '.', ...
         'Color', constellation_colors(c, :), 'MarkerSize', 4, ...
         'DisplayName', sprintf('%s (%d blocked)', constellation_names(c), ...
                                nnz(on_side & blocked)));
end
plot(along_km(blocked), perpendicular_km(blocked), 'o', 'Color', 'r', ...
     'MarkerSize', 3, ...
     'DisplayName', sprintf('blocked: %d of %d signals', nnz(blocked), numel(blocked)));
plot(cone_along_km, cone_km, 'k-', 'LineWidth', 1.2, ...
     'DisplayName', 'mask shadow edge (lines converge on L1)');
annotation_x_km = -48000;
l1_note = sprintf('L1 is %.0f km to the right', mean(distance_km));
text(annotation_x_km, 2000, {'\leftarrow away from L1', l1_note}, ...
     'FontSize', 9);
xlabel('Distance along the Earth-to-L1 axis [km]');
ylabel('Distance from the axis [km]');
legend('Location', 'northeastoutside');
axis equal;
xlim([-50000 50000]);
ylim([0 50000]);
grid on;
title('Earth blocking, all satellites and samples of 2027-01-01 (dotted: orbit radii)');
exportgraphics(figure_blocking, fullfile(out_folder, 'blocking.png'));

%% Check 3: C/N0 against off-boresight angle, with each pattern's curve
families = ["gps_iii", "glonass", "beidou", "galileo"];
% Dots: every member of the constellation, so the GPS dots include IIR,
% IIR-M and IIF, 0.7 to 1.0 dB above the GPS III curve.
family_labels = ["GPS, all blocks (curve: GPS III)", "GLONASS", "BeiDou", ...
                 "Galileo"] + " pattern at mean range";
colors = lines(numel(families));
figure_cn0 = figure('Visible', 'off');
theme(figure_cn0, 'light');
hold on;
mean_range_km = mean(geometry.range_km(~blocked));
for f = 1:numel(families)
    members = startsWith(types, extractBefore(families(f) + "_", "_"));
    angles = geometry.off_boresight_deg(:, members);
    values = visibility.cn0_dbhz(:, members);
    plot(angles(:), values(:), '.', 'Color', colors(f, :), 'HandleVisibility', 'off');
    family = patterns.(families(f));
    curve = gnssL1Support.carrierToNoise(mean_range_km, family.eirp_dbw);
    plot(family.off_boresight_deg, curve, '-', 'Color', colors(f, :), ...
         'LineWidth', 1.5, ...
         'DisplayName', family_labels(f));
end
yline(THRESHOLD_DBHZ, 'k--', sprintf('%g dB-Hz', THRESHOLD_DBHZ), ...
      'HandleVisibility', 'off');
xlabel('Off-boresight angle [deg]');
ylabel('C/N0 at L1 [dB-Hz]');
xlim([0 80]);
legend('Location', 'northeast');
title('Every unblocked signal of the day (dots) against the expected curves');
exportgraphics(figure_cn0, fullfile(out_folder, 'cn0.png'));

%% Check 4: trackable satellites over the day
hours = (epochs_et - start_et) / 3600;
figure_count = figure('Visible', 'off');
theme(figure_count, 'light');
hold on;
for constellation = ["gps", "glonass", "galileo", "beidou"]
    members = elements.constellation == constellation;
    stairs(hours, sum(visibility.is_trackable(:, members), 2), ...
           'DisplayName', constellation);
end
stairs(hours, sum(visibility.is_trackable, 2), 'k', 'LineWidth', 1.5, ...
       'DisplayName', 'all');
yline(4, 'k:', '4 for a fix', 'HandleVisibility', 'off');
xlabel('Hours since 2027-01-01 00:00 UTC');
ylabel('Trackable satellites');
legend('Location', 'northeast');
title(sprintf('Satellites above %g dB-Hz at L1', THRESHOLD_DBHZ));
exportgraphics(figure_count, fullfile(out_folder, 'trackable.png'));

total = sum(visibility.is_trackable, 2);
fprintf('\nTrackable: mean %.2f, min %d, max %d; 4 or more %.0f%% of samples.\n', ...
        mean(total), min(total), max(total), 100 * mean(total >= 4));
% Peters et al. 2026's receiver (sec. 2.3) is better by the gain gap and
% the temperature ratio: the same count at a threshold that much lower.
PETERS_GAIN_DBI = 16;
PETERS_TEMPERATURE_K = 175;
peters_offset_db = PETERS_GAIN_DBI - study.receive_gain_dbi + ...
    10 * log10(study.system_temperature_k / PETERS_TEMPERATURE_K);
peters_total = sum(visibility.cn0_dbhz >= THRESHOLD_DBHZ - peters_offset_db, 2);
fprintf(['With Peters et al. 2026 receiver values: mean %.2f ', ...
         '(their NRHO week, 23 dB-Hz: 6.3).\n'], ...
        mean(peters_total));
