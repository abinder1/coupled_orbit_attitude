% Copyright (c) 2026 Andrew Binder
%
% CHECKVISIBILITYDAY One day of GNSS visibility at Earth-Moon L1, with checks.
%   Through gnssL1Support.simulateWindow, propagates the saved CelesTrak
%   snapshot over 2027-01-01 at 5 min steps, places the receiver at L1 and
%   decides which satellites it can track (gnssL1Support.link.trackable). It
%   prints a link budget worked term by term for one signal and saves three
%   figures to test_results/gnss_l1_check/ (.png, .pdf and .fig, at AIAA
%   print size): blocking (Earth blocking against the 1000 km mask), cn0
%   (C/N0 against off-boresight angle with each pattern's expected curve)
%   and trackable (trackable satellites over the day).
%   checkTransmitPatterns draws the patterns themselves.
%   Needs EMFRAME_DE440_*, EMFRAME_MICE_ROOT, EMFRAME_LSK and
%   GNSS_PATTERNS_ROOT in the local config.

config_path = coa.sim.ephemerisConfigPath();
kernels = gnssL1Support.elements.loadSpice(config_path);
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_folder = fullfile(root, 'test_results', 'gnss_l1_check');
if ~isfolder(out_folder)
    mkdir(out_folder);
end

%% Figure style: AIAA print width, Okabe-Ito colors, one name per constellation
STYLE = gnssL1Support.figures.style();
CONSTELLATIONS = ["gps", "glonass", "galileo", "beidou"];
DISPLAY_NAMES = arrayfun(@(c) STYLE.constellation_names.(c), CONSTELLATIONS);

%% Samples, satellites and the L1 receiver
STEP_S = 300;
DAY_S = 86400;
study = gnssL1Support.studySettings();
EARTH_RADIUS_KM = study.earth_radius_km;
MASK_RADIUS_KM = EARTH_RADIUS_KM + study.mask_height_km;
THRESHOLD_DBHZ = study.threshold_dbhz;

start_et = cspice_str2et('2027-01-01T00:00:00');
window = gnssL1Support.simulateWindow(start_et, DAY_S, STEP_S, config_path);
receiver_km = window.receiver.receiver_km;
count = numel(window.epochs_et);
fprintf('mu %.9f, L1 at %.6f of the Earth-Moon distance from Earth.\n', ...
        window.receiver.mu, window.receiver.x_l1 + window.receiver.mu);
fprintf('Receiver distance from Earth: %.0f to %.0f km.\n', ...
        min(vecnorm(receiver_km)), max(vecnorm(receiver_km)));

%% Check 1: one link budget worked term by term
[~, best] = max(window.visibility.cn0_dbhz(:));
[t, s] = ind2sub(size(window.visibility.cn0_dbhz), best);
pattern = window.patterns.(window.types(s));
eirp = interp1(pattern.off_boresight_deg, pattern.eirp_dbw, ...
               window.geometry.off_boresight_deg(t, s));
% The physical constants are restated here on purpose, so this check does
% not share carrierToNoise's; the receiver values come from studySettings.
loss = 20 * log10(4 * pi * window.geometry.range_km(t, s) * 1e3 / ...
                  (299792458 / 1575.42e6));
noise = 10 * log10(1.380649e-23 * study.system_temperature_k);
fprintf('\nStrongest signal: %s (%s), sample %d\n', window.elements.name(s), ...
        window.types(s), t);
fprintf('  off boresight %.2f deg, range %.0f km\n', ...
        window.geometry.off_boresight_deg(t, s), ...
        window.geometry.range_km(t, s));
fprintf('  EIRP %.2f dBW - path loss %.2f dB + %g dBi - (%.2f dBW/Hz)\n', ...
        eirp, loss, study.receive_gain_dbi, noise);
fprintf('  = %.3f dB-Hz by hand, %.3f dB-Hz from carrierToNoise\n', ...
        eirp - loss + study.receive_gain_dbi - noise, window.visibility.cn0_dbhz(t, s));

%% Check 2: blocking against the mask, in Earth-L1 axis coordinates
axis_unit = receiver_km ./ vecnorm(receiver_km);
along_km = squeeze(sum(window.satellites_km .* axis_unit, 1));
perpendicular_km = squeeze(vecnorm(window.satellites_km - axis_unit .* ...
                                   reshape(along_km, 1, count, []), 2, 1));
blocked = window.geometry.earth_blocked;
% Lines converge on L1, distance D: a satellite behind Earth (along < 0) at
% perpendicular distance p passes Earth's center at p D / hypot(D - along, p)
% (similar triangles), so it is blocked when that is below the mask radius.
distance_km = vecnorm(receiver_km).';
miss_km = perpendicular_km .* distance_km ./ ...
    hypot(distance_km - along_km, perpendicular_km);
predicted = along_km < 0 & miss_km < MASK_RADIUS_KM;
fprintf('\n%d samples of %d satellites.\n', count, size(blocked, 2));
fprintf('Blocked signals: %d of %d; the similar-triangle rule disagrees on %d.\n', ...
        nnz(blocked), numel(blocked), nnz(blocked ~= predicted));
for c = 1:numel(CONSTELLATIONS)
    members = window.elements.constellation == CONSTELLATIONS(c);
    fprintf('  %s: %d blocked\n', DISPLAY_NAMES(c), nnz(blocked(:, members)));
end

% A trackable signal must also leave its satellite within the body cut:
% count the unblocked signals past it.
cut = ~blocked & window.geometry.off_boresight_deg >= study.body_cut_deg;
fprintf('Past the %g deg body cut: %d of the %d unblocked signals.\n', ...
        study.body_cut_deg, nnz(cut), nnz(~blocked));
cone_along_km = linspace(-50000, 0, 50);
cone_km = MASK_RADIUS_KM * (mean(distance_km) - cone_along_km) / mean(distance_km);

% Equal axes, so Earth and the mask are circles. Each dot is one
% satellite at one sample, rotated about the Earth-L1 axis into this half
% plane; blocking is symmetric about that axis, so nothing is lost.
% Taller than wide enough for the half plane, so the legend fits below it.
BLOCKING_HEIGHT_CM = 12;
figure_blocking = gnssL1Support.figures.create(STYLE.width_cm, BLOCKING_HEIGHT_CM, ...
                                               STYLE.font_size);
hold on;
turn = linspace(0, pi, 181);
fill(EARTH_RADIUS_KM * cos(turn), EARTH_RADIUS_KM * sin(turn), [0.75 0.85 1], ...
     'EdgeColor', [0.2 0.4 0.8], 'DisplayName', 'Earth');
plot(MASK_RADIUS_KM * cos(turn), MASK_RADIUS_KM * sin(turn), 'b--', ...
     'DisplayName', 'Mask, 1000 km above Earth');
for c = 1:numel(CONSTELLATIONS)
    members = window.elements.constellation == CONSTELLATIONS(c);
    on_side = repmat(members.', count, 1);
    plot(along_km(on_side & ~blocked), perpendicular_km(on_side & ~blocked), '.', ...
         'Color', STYLE.constellation_colors.(CONSTELLATIONS(c)), 'MarkerSize', 4, ...
         'DisplayName', sprintf('%s, %d blocked', DISPLAY_NAMES(c), ...
                                nnz(on_side & blocked)));
end
plot(along_km(blocked), perpendicular_km(blocked), 'o', 'Color', 'k', ...
     'MarkerSize', 3, ...
     'DisplayName', sprintf('Blocked, %d of %s pairs', nnz(blocked), ...
                            gnssL1Support.figures.withSeparators(numel(blocked))));
plot(cone_along_km, cone_km, 'k-', 'LineWidth', 1.2, ...
     'DisplayName', 'Mask shadow edge');
% The note goes in the empty top-left corner, clear of Earth and the mask.
NOTE_POSITION_KM = [-48000, 45000];
l1_note = sprintf('L_1 is %s km to the right', ...
                  gnssL1Support.figures.withSeparators(mean(distance_km)));
text(NOTE_POSITION_KM(1), NOTE_POSITION_KM(2), {'\leftarrow Away from L_1', l1_note});
xlabel('Distance along the Earth-to-L_1 axis, km');
ylabel('Distance from the axis, km');
legend('Location', 'southoutside', 'NumColumns', 2);
axis equal;
xlim([-50000 50000]);
ylim([0 50000]);
blocking_axes = gca;
% Every 20,000 km: 12 pt labels with separators do not fit closer.
set(blocking_axes, 'XTick', -40000:20000:40000, 'YTick', 0:10000:50000);
% Whole kilometers with thousands separators, not a x10^4 multiplier.
blocking_axes.XAxis.Exponent = 0;
blocking_axes.YAxis.Exponent = 0;
xtickformat(blocking_axes, '%,.0f');
ytickformat(blocking_axes, '%,.0f');
grid on;
gnssL1Support.figures.write(figure_blocking, fullfile(out_folder, 'blocking'));

%% Check 3: C/N0 against off-boresight angle, with each pattern's curve
families = ["gps_iii", "glonass", "beidou", "galileo"];
% Dots: every member of the constellation; every GPS block has the GPS III
% EIRP, so all GPS dots lie on its curve.
family_labels = ["GPS (curve: GPS III)", "GLONASS", "BeiDou", "Galileo"];
% Each family's constellation, for its color: gps_iii is GPS.
family_constellations = ["gps", "glonass", "beidou", "galileo"];
CN0_HEIGHT_CM = 8;
figure_cn0 = gnssL1Support.figures.create(STYLE.width_cm, CN0_HEIGHT_CM, ...
                                          STYLE.font_size);
hold on;
mean_range_km = mean(window.geometry.range_km(~blocked));
fprintf('Mean range of the unblocked signals: %.0f km.\n', mean_range_km);
% The range barely changes over the day, so the dots fall on their curve:
% the curves are drawn faint and thin, the dots large on top of them.
CURVE_FADE = 0.55;   % share of white mixed into a curve's color
DOT_SIZE = 10;
dots = gobjects(1, numel(families));
for f = 1:numel(families)
    members = startsWith(window.types, extractBefore(families(f) + "_", "_"));
    angles = window.geometry.off_boresight_deg(:, members);
    values = window.visibility.cn0_dbhz(:, members);
    color = STYLE.constellation_colors.(family_constellations(f));
    family = window.patterns.(families(f));
    curve = gnssL1Support.link.carrierToNoise(mean_range_km, family.eirp_dbw);
    plot(family.off_boresight_deg, curve, '-', ...
         'Color', color + CURVE_FADE * (1 - color), 'LineWidth', 1, ...
         'HandleVisibility', 'off');
    dots(f) = plot(angles(:), values(:), '.', 'Color', color, ...
                   'MarkerSize', DOT_SIZE, 'DisplayName', family_labels(f));
end
uistack(dots, 'top');
pattern_key = plot(NaN, NaN, '-', ...
                   'Color', STYLE.dark_grey + CURVE_FADE * (1 - STYLE.dark_grey), ...
                   'LineWidth', 1, 'DisplayName', 'Pattern at the mean range');
yline(THRESHOLD_DBHZ, 'k--', sprintf('%g dB-Hz', THRESHOLD_DBHZ), ...
      'HandleVisibility', 'off', 'FontName', STYLE.font_name, ...
      'FontSize', STYLE.font_size);
xlabel('Off-boresight angle, deg');
ylabel('C/N_0 at L_1, dB-Hz');
xlim([0 80]);
grid on;
% Named handles keep the legend in family order: uistack reordered them.
legend([dots, pattern_key], 'Location', 'northeast');
gnssL1Support.figures.write(figure_cn0, fullfile(out_folder, 'cn0'));

%% Check 4: trackable satellites over the day
hours = (window.epochs_et - start_et) / 3600;
total = sum(window.visibility.is_trackable, 2);
figure_count = gnssL1Support.figures.create(STYLE.width_cm, STYLE.panel_height_cm, ...
                                            STYLE.font_size);
hold on;
for c = 1:numel(CONSTELLATIONS)
    members = window.elements.constellation == CONSTELLATIONS(c);
    stairs(hours, sum(window.visibility.is_trackable(:, members), 2), ...
           'Color', STYLE.constellation_colors.(CONSTELLATIONS(c)), 'LineWidth', 1, ...
           'DisplayName', DISPLAY_NAMES(c));
end
stairs(hours, total, 'k', 'LineWidth', 1.5, 'DisplayName', 'All');
yline(study.fix_satellites, '--', 'Color', STYLE.dark_grey, 'LineWidth', 1.5, ...
      'DisplayName', 'Four for a fix');
xlabel('Time since 2027-01-01 00:00 UTC, h');
ylabel('Trackable satellites');
% Headroom above the busiest sample keeps the two-row legend off the lines.
LEGEND_HEADROOM = 1.8;
xlim([0 24]);
ylim([0, ceil(LEGEND_HEADROOM * max(total))]);
set(gca, 'XTick', 0:3:24, 'Box', 'on', 'TickDir', 'out');
grid on;
LEGEND_COLUMNS = 3;
legend('Location', 'north', 'NumColumns', LEGEND_COLUMNS);
gnssL1Support.figures.write(figure_count, fullfile(out_folder, 'trackable'));

fprintf('\nTrackable: mean %.2f, min %d, max %d; %d or more %.0f%% of samples.\n', ...
        mean(total), min(total), max(total), study.fix_satellites, ...
        100 * mean(total >= study.fix_satellites));
% Peters et al. 2026's receiver (sec. 2.3) is better by the gain gap and
% the temperature ratio: the same count at a threshold that much lower.
PETERS_GAIN_DBI = 16;
PETERS_TEMPERATURE_K = 175;
peters_offset_db = PETERS_GAIN_DBI - study.receive_gain_dbi + ...
    10 * log10(study.system_temperature_k / PETERS_TEMPERATURE_K);
peters_total = sum(window.visibility.cn0_dbhz >= THRESHOLD_DBHZ - peters_offset_db, 2);
fprintf(['With Peters et al. 2026 receiver values: mean %.2f ', ...
         '(their NRHO week, 23 dB-Hz: 6.3).\n'], ...
        mean(peters_total));
