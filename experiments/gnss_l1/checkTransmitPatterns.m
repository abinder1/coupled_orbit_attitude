% Copyright (c) 2026 Andrew Binder
%
% CHECKTRANSMITPATTERNS Draw the GNSS transmit patterns against their sources.
%   Saves three figures (.png, .pdf and .fig) to test_results/gnss_l1_check/
%   and prints the
%   values to compare with published plots:
%     pattern_gps_iii           every azimuth cut of the GPS III SVN79 L1
%                               table and the azimuth mean the code uses
%     pattern_galileo           every azimuth cut of the GRAP E1 sheet, its
%                               0 and 45 deg cuts (the GRAP document's
%                               figs. 5 and 6), the mean and the pilot share
%     pattern_eirp_by_type      the EIRP of each transmitter type (the
%                               supplement's figure: no title inside, as
%                               AIAA asks)
%   Each marks the boresight peak, first null and first side lobe of the
%   mean, the 80 deg body cut, and the band from Earth's limb to the mask
%   edge seen from each constellation's orbit: a signal to L1 that clears
%   the mask leaves its satellite at least that far off boresight.
%   Needs EMFRAME_MICE_ROOT, EMFRAME_LSK and GNSS_PATTERNS_ROOT in the
%   local config.

config_path = coa.sim.ephemerisConfigPath();
kernels = gnssL1Support.elements.loadSpice(config_path);
settings = emframe.de440.readSettings(config_path, "GNSS_PATTERNS_ROOT");
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_folder = fullfile(root, 'test_results', 'gnss_l1_check');
if ~isfolder(out_folder)
    mkdir(out_folder);
end

%% Patterns and orbit radii
study = gnssL1Support.studySettings();
EARTH_RADIUS_KM = study.earth_radius_km;
MASK_RADIUS_KM = EARTH_RADIUS_KM + study.mask_height_km;
EARTH_GM_KM3_S2 = 398600.4418;
MEAN_MOTION_ROW = 9;          % cspice_getelm's element array, rad/min
MEO_MAX_PERIOD_MIN = 1000;    % BeiDou GEO and IGSO orbit in 1436 min
BODY_CUT_DEG = study.body_cut_deg;
grey = [0.78 0.78 0.78];

gps_csv = fullfile(root, 'data', 'gnss_l1', 'gps_iii_svn79_l1_directivity.csv');
grap_folder = fullfile(settings.GNSS_PATTERNS_ROOT, 'galileo');
[gps_mean, gps_raw] = gnssL1Support.patterns.readGps(gps_csv);
[galileo_mean, galileo_raw] = gnssL1Support.patterns.readGalileo(grap_folder);
patterns = gnssL1Support.patterns.forTypes(grap_folder, gps_csv);

% Semi-major axis from the mean motion, a = (GM / n^2)^(1/3), median per
% constellation over its MEO satellites.
elements = gnssL1Support.elements.read(fullfile(root, 'data', 'gnss_l1', ...
                                                'celestrak_20261229'));
mean_motion_rad_min = elements.sgp4(MEAN_MOTION_ROW, :).';
is_meo = 2 * pi ./ mean_motion_rad_min < MEO_MAX_PERIOD_MIN;
radius_km = (EARTH_GM_KM3_S2 ./ (mean_motion_rad_min / 60).^2).^(1 / 3);
constellations = ["gps", "glonass", "galileo", "beidou"];
orbit_radius_km = zeros(size(constellations));
for c = 1:numel(constellations)
    members = elements.constellation == constellations(c) & is_meo;
    orbit_radius_km(c) = median(radius_km(members));
end
limb_deg = asind(EARTH_RADIUS_KM ./ orbit_radius_km);
mask_edge_deg = asind(MASK_RADIUS_KM ./ orbit_radius_km);
fprintf('Earth limb seen from MEO: %.1f to %.1f deg; mask edge %.1f to %.1f deg.\n', ...
        min(limb_deg), max(limb_deg), min(mask_edge_deg), max(mask_edge_deg));

%% GPS III: raw cuts and their mean
figure_gps = newFigure();
plot(gps_raw.off_boresight_deg, gps_raw.directivity_dbi, '-', 'Color', grey, ...
     'LineWidth', 0.5, 'HandleVisibility', 'off');
plot(NaN, NaN, '-', 'Color', grey, ...
     'DisplayName', '36 azimuth cuts, \phi = 0 to 350 deg (raw table)');
plot(gps_mean.off_boresight_deg, gps_mean.gain_dbi, 'k-', 'LineWidth', 2.5, ...
     'DisplayName', 'azimuth mean of linear power (used)');
gps_features = markPatternFeatures(gps_mean.off_boresight_deg, gps_mean.gain_dbi, ...
                                   'dBi');
markGeometry(BODY_CUT_DEG, limb_deg, mask_edge_deg);
finishFigure(figure_gps, fullfile(out_folder, 'pattern_gps_iii'), ...
             'YLabel', 'L1 RHCP directivity, dBi', 'LegendLocation', 'southwest', ...
             'Title', ['GPS III SVN79 L1 directivity (Lockheed Martin table), ', ...
                       'used for every non-Galileo type']);

%% Galileo: raw cuts, the GRAP document's two cuts, the mean and the pilot
figure_galileo = newFigure();
plot(galileo_raw.off_boresight_deg, galileo_raw.eirp_dbw, '-', 'Color', grey, ...
     'LineWidth', 0.3, 'HandleVisibility', 'off');
plot(NaN, NaN, '-', 'Color', grey, ...
     'DisplayName', '360 azimuth cuts, 0 to 359 deg (GRAP mean sheet)');
cut_azimuths_deg = [0 45];
cut_figures = [5 6];          % the GRAP document's figure numbers
cut_colors = [0.1 0.4 0.85; 0.2 0.65 0.3];
cut_features = struct('peak', {}, 'null', {}, 'lobe', {});
for k = 1:numel(cut_azimuths_deg)
    row = galileo_raw.azimuth_deg == cut_azimuths_deg(k);
    plot(galileo_raw.off_boresight_deg, galileo_raw.eirp_dbw(row, :), '-', ...
         'Color', cut_colors(k, :), 'LineWidth', 1.2, ...
         'DisplayName', sprintf('azimuth %g deg cut (GRAP doc. fig. %d)', ...
                                cut_azimuths_deg(k), cut_figures(k)));
    cut_features(k) = patternFeatures(galileo_raw.off_boresight_deg, ...
                                      galileo_raw.eirp_dbw(row, :));
end
plot(galileo_mean.off_boresight_deg, galileo_mean.eirp_dbw, 'k-', 'LineWidth', 2.5, ...
     'DisplayName', 'azimuth mean of linear power, E1-B + E1-C');
plot(patterns.galileo.off_boresight_deg, patterns.galileo.eirp_dbw, '-', ...
     'Color', [0.85 0.33 0.1], 'LineWidth', 2.5, ...
     'DisplayName', 'used: pilot E1-C only, mean - 3 dB');
galileo_features = markPatternFeatures(galileo_mean.off_boresight_deg, ...
                                       galileo_mean.eirp_dbw, 'dBW');
markGeometry(BODY_CUT_DEG, limb_deg, mask_edge_deg);
finishFigure(figure_galileo, fullfile(out_folder, 'pattern_galileo'), ...
             'YLabel', 'E1 EIRP, dBW', 'LegendLocation', 'southwest', ...
             'Title', 'Galileo GRAP E1 EIRP (EU 2024, issue 1.0)');

%% EIRP of each transmitter type, as the link budget uses it
type_names = string(fieldnames(patterns)).';
style = gnssL1Support.figures.style();
names = style.constellation_names;
DISPLAY_NAMES = struct('gps_iii', names.gps + ", every block", ...
                       'glonass', names.glonass, 'beidou', names.beidou, ...
                       'galileo', names.galileo);
% Each drawn type's constellation, for its color.
TYPE_CONSTELLATIONS = struct('gps_iii', "gps", 'glonass', "glonass", ...
                             'beidou', "beidou", 'galileo', "galileo");
figure_eirp = newFigure();
for k = 1:numel(type_names)
    name = type_names(k);
    % Every GPS block has the GPS III EIRP: one line stands for all.
    if ismember(name, ["gps_iir", "gps_iirm", "gps_iif"])
        continue
    end
    label = DISPLAY_NAMES.(name) + ": " + patterns.(name).power_text;
    plot(patterns.(name).off_boresight_deg, patterns.(name).eirp_dbw, '-', ...
         'Color', style.constellation_colors.(TYPE_CONSTELLATIONS.(name)), ...
         'LineWidth', 1.8, 'DisplayName', label);
end
markGeometry(BODY_CUT_DEG, limb_deg, mask_edge_deg);
% Every curve stays above 0 dBW out to 55 deg, so the room below 0 dBW
% holds the legend, clear of the curves and the body-cut line.
EIRP_LIMITS_DBW = [-25 30];
ylim(EIRP_LIMITS_DBW);
finishFigure(figure_eirp, fullfile(out_folder, 'pattern_eirp_by_type'), ...
             'YLabel', 'Transmit EIRP, dBW', 'LegendLocation', 'southwest');

%% Values to compare with published plots
feature_format = ['peak %.2f %s at %g deg, first null %.2f %s at %g deg, ', ...
                  'first side lobe %.2f %s at %g deg.\n'];
printFeatures('GPS III mean', gps_features, 'dBi', feature_format);
for k = 1:numel(cut_azimuths_deg)
    printFeatures(sprintf('Galileo %g deg cut', cut_azimuths_deg(k)), ...
                  cut_features(k), 'dBW', feature_format);
end
printFeatures('Galileo mean', galileo_features, 'dBW', feature_format);
for name = type_names
    fprintf('  %-9s EIRP at 0, 12 and 30 deg: %.2f, %.2f, %.2f dBW\n', name, ...
            interp1(patterns.(name).off_boresight_deg, patterns.(name).eirp_dbw, ...
                    [0 12 30]));
end

function handle = newFigure()
    % An invisible light-theme figure of the page width, held, ready for lines.
    HEIGHT_CM = 11;
    style = gnssL1Support.figures.style();
    handle = gnssL1Support.figures.create(style.width_cm, HEIGHT_CM, style.font_size);
    hold on;
end

function finishFigure(handle, base_path, options)
    % Axis labels, grid, legend and title (none unless given), then save
    % the figure to base_path (.png, .pdf and .fig).
    arguments
        handle (1, 1) matlab.ui.Figure
        base_path (1, 1) string
        options.YLabel (1, 1) string
        options.LegendLocation (1, 1) string
        options.Title (1, 1) string = ""
    end
    xlabel('Off-boresight angle, deg');
    ylabel(options.YLabel);
    xlim([0 90]);
    grid on;
    legend('Location', options.LegendLocation);
    title(options.Title);
    gnssL1Support.figures.write(handle, base_path);
end

function features = patternFeatures(angles_deg, values)
    % Boresight peak, first null after it and largest lobe beyond that
    % null. features has fields peak, null and lobe, each a struct with
    % value (the pattern's unit) and angle_deg.
    [~, at_peak] = max(values);
    minima = find(islocalmin(values));
    at_null = minima(find(minima > at_peak, 1));
    [~, offset] = max(values(at_null:end));
    at_lobe = at_null + offset - 1;
    point = @(index) struct('value', values(index), 'angle_deg', angles_deg(index));
    features = struct('peak', point(at_peak), 'null', point(at_null), ...
                      'lobe', point(at_lobe));
end

function features = markPatternFeatures(angles_deg, values, unit)
    % Marks the features of patternFeatures on a mean pattern, numbered,
    % with their values in a box at the top right.
    features = patternFeatures(angles_deg, values);
    names = ["peak", "null", "lobe"];
    labels = ["1 peak", "2 first null", "3 first side lobe"];
    lines_text = strings(1, 3);
    for k = 1:3
        value = features.(names(k)).value;
        angle = features.(names(k)).angle_deg;
        plot(angle, value, 'kd', 'MarkerFaceColor', 'y', 'MarkerSize', 8, ...
             'HandleVisibility', 'off');
        text(angle, value + 2, extractBefore(labels(k), " "), ...
             'FontWeight', 'bold', 'HorizontalAlignment', 'center');
        lines_text(k) = sprintf('%s: %.1f %s at %g deg', labels(k), value, unit, angle);
    end
    text(0.98, 0.97, ["Mean pattern:", lines_text], 'Units', 'normalized', ...
         'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
         'BackgroundColor', 'w', 'EdgeColor', [0.6 0.6 0.6]);
end

function markGeometry(body_cut_deg, limb_deg, mask_edge_deg)
    % Marks the body cut and the band from Earth's limb to the mask edge,
    % whose angles the script prints. The line's label takes the figure's
    % typeface, which xline does not inherit.
    style = gnssL1Support.figures.style();
    xline(body_cut_deg, 'r-', ...
          sprintf('%g deg body cut', body_cut_deg), ...
          'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off', ...
          'FontName', style.font_name, 'FontSize', style.font_size);
    xregion(min(limb_deg), max(mask_edge_deg), 'FaceColor', [0.3 0.5 0.9], ...
            'FaceAlpha', 0.15, 'DisplayName', 'Earth limb to mask edge');
end

function printFeatures(label, features, unit, feature_format)
    % One line of peak, null and side lobe values with their angles.
    fprintf(['%s: ', feature_format], label, ...
            features.peak.value, unit, features.peak.angle_deg, ...
            features.null.value, unit, features.null.angle_deg, ...
            features.lobe.value, unit, features.lobe.angle_deg);
end
