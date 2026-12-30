% Copyright (c) 2026 Andrew Binder
%
% CHECKCOVARIANCEDAY One day of GNSS position covariance at Earth-Moon L1.
%   Simulates 2027-01-01 at 5 min steps (gnssL1Support.simulateWindow),
%   builds the 3x3 fix covariance at each sample in the rotating axes
%   (gnssL1Support.link.positionCovariance), and saves two figures to
%   test_results/gnss_l1_check/, each as a 300 dpi PNG and a vector PDF:
%     covariance_day  (a) 1-sigma semi-axes (square roots of the
%                     eigenvalues), (b) the angle between the major axis and
%                     the line from L1 to Earth, (c) the trackable count,
%                     against time; samples with no fix are shaded
%     ellipsoids      1-sigma ellipses of the position at four times of day,
%                     projected on the rotating planes: (a) x-y and (b) x-z,
%                     x in km and the other axis in m, since the ellipsoid
%                     is about 100 times longer along the Earth line than
%                     across it; (c) y-z, across the Earth line, true scale
%   It prints one covariance taken apart by hand and the day's medians.
%   Needs EMFRAME_DE440_*, EMFRAME_MICE_ROOT, EMFRAME_LSK and
%   GNSS_PATTERNS_ROOT in the local config.

config_path = coa.sim.ephemerisConfigPath();
kernels = gnssL1Support.elements.loadSpice(config_path);
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_folder = fullfile(root, 'test_results', 'gnss_l1_check');
if ~isfolder(out_folder)
    mkdir(out_folder);
end

%% The day and its covariances
STEP_S = 300;
DAY_S = 86400;
SECONDS_PER_HOUR = 3600;
start_et = cspice_str2et('2027-01-01T00:00:00');
window = gnssL1Support.simulateWindow(start_et, DAY_S, STEP_S, config_path);
fix = gnssL1Support.link.positionCovariance(window.receiver, window.satellites_km, ...
                                            window.visibility.is_trackable);
hours = (window.epochs_et - start_et) / SECONDS_PER_HOUR;
has_fix = squeeze(~isnan(fix.covariance_m2(1, 1, :))).';

% L1 lies on the rotating x axis between Earth (at -mu) and the Moon, so
% the line from L1 to Earth is -x in rotating axes.
TO_EARTH = [-1; 0; 0];

% Semi-axes (largest first) and the major axis's angle to the Earth line.
sample_count = numel(hours);
semi_axes_m = nan(3, sample_count);
major_angle_deg = nan(1, sample_count);
major_axes = nan(3, sample_count);
for t = find(has_fix)
    [vectors, values] = eig(fix.covariance_m2(:, :, t), 'vector');
    [values, order] = sort(values, 'descend');
    semi_axes_m(:, t) = sqrt(values);
    major_axes(:, t) = vectors(:, order(1));
    major_angle_deg(t) = acosd(min(1, abs(major_axes(:, t).' * TO_EARTH)));
end

%% Figure style: a two-column journal page, Okabe-Ito colors
FIGURE_WIDTH_CM = 17;
DAY_HEIGHT_CM = 15;
ELLIPSES_HEIGHT_CM = 6.5;
FONT_SIZE = 9;
COLORS = [0 114 178; 213 94 0; 0 158 115; 204 121 167] / 255;
NO_FIX_GREY = [0.9 0.9 0.9];

%% Figure 1: semi-axes, major-axis angle and count over the day
figure_day = publicationFigure(FIGURE_WIDTH_CM, DAY_HEIGHT_CM, FONT_SIZE);
layout = tiledlayout(figure_day, 3, 1, 'TileSpacing', 'tight', 'Padding', 'compact');
no_fix_hours = hours(~has_fix);
step_hours = STEP_S / SECONDS_PER_HOUR;

axes_semi = nexttile(layout);
semi_lines = semilogy(axes_semi, hours, semi_axes_m, '.-', 'LineWidth', 1, ...
                      'MarkerSize', 5);
colororder(axes_semi, COLORS(1:3, :));
ylim(axes_semi, 10.^[floor(log10(min(semi_axes_m(:)))), ...
                     ceil(log10(max(semi_axes_m(:))))]);
shadeNoFix(axes_semi, no_fix_hours, step_hours, NO_FIX_GREY);
ylabel(axes_semi, '1\sigma semi-axis (m)');
legend(semi_lines, ["major (along the Earth line)", "intermediate", "minor"], ...
       'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');

axes_angle = nexttile(layout);
plot(axes_angle, hours, major_angle_deg, '.', 'Color', COLORS(1, :), 'MarkerSize', 6);
shadeNoFix(axes_angle, no_fix_hours, step_hours, NO_FIX_GREY);
ylim(axes_angle, [0, ceil(max(major_angle_deg))]);
ylabel(axes_angle, {'major axis to', 'Earth line (deg)'});

axes_count = nexttile(layout);
stairs(axes_count, hours, fix.satellite_count, 'k', 'LineWidth', 1);
shadeNoFix(axes_count, no_fix_hours, step_hours, NO_FIX_GREY);
yline(axes_count, gnssL1Support.studySettings().fix_satellites, ':', ...
      'Color', [0.4 0.4 0.4], 'LineWidth', 1);
ylim(axes_count, [0, max(fix.satellite_count) + 1]);
ylabel(axes_count, 'trackable satellites');
xlabel(axes_count, 'time since 2027-01-01 00:00 UTC (h)');

panels = [axes_semi, axes_angle, axes_count];
linkaxes(panels, 'x');
xlim(axes_count, [0 24]);
set(panels, 'XTick', 0:3:24, 'Box', 'on', 'Layer', 'top', 'TickDir', 'out');
set([axes_semi, axes_angle], 'XTickLabel', []);
labelPanels(panels);
saveFigure(figure_day, fullfile(out_folder, 'covariance_day'));

%% Figure 2: 1-sigma ellipses on the rotating planes at four times of day
SHOWN_HOURS = 0:6:18;
METERS_PER_KM = 1000;
angles = linspace(0, 2 * pi, 361);
circle = [cos(angles); sin(angles)];
figure_ellipses = publicationFigure(FIGURE_WIDTH_CM, ELLIPSES_HEIGHT_CM, FONT_SIZE);
layout = tiledlayout(figure_ellipses, 1, 3, 'TileSpacing', 'compact', ...
                     'Padding', 'compact');
planes = {[1 2], [1 3], [2 3]};
axis_names = ["x", "y", "z"];
panels = gobjects(1, 3);
for p = 1:3
    panels(p) = nexttile(layout);
    hold(panels(p), 'on');
end
fix_indices = find(has_fix);
for k = 1:numel(SHOWN_HOURS)
    [~, nearest] = min(abs(hours(fix_indices) - SHOWN_HOURS(k)));
    t = fix_indices(nearest);
    label = sprintf('%02.0f:%02.0f UTC, %d satellites', floor(hours(t)), ...
                    mod(hours(t), 1) * 60, fix.satellite_count(t));
    for p = 1:3
        % The 1-sigma ellipse of the 2x2 block of this plane.
        block_m2 = fix.covariance_m2(planes{p}, planes{p}, t);
        [vectors, values] = eig(block_m2, 'vector');
        ellipse_m = vectors * diag(sqrt(values)) * circle;
        if p < 3   % x in km on the planes that hold the Earth line
            ellipse_m(1, :) = ellipse_m(1, :) / METERS_PER_KM;
        end
        plot(panels(p), ellipse_m(1, :), ellipse_m(2, :), 'LineWidth', 1.2, ...
             'Color', COLORS(k, :), 'DisplayName', label);
    end
end
for p = 1:2
    xlabel(panels(p), 'x (km): Earth \leftarrow  \rightarrow Moon');
    ylabel(panels(p), axis_names(planes{p}(2)) + " (m)");
end
xlabel(panels(3), 'y (m)');
ylabel(panels(3), 'z (m)');
axis(panels(3), 'equal');
set(panels, 'Box', 'on', 'TickDir', 'out', 'XGrid', 'on', 'YGrid', 'on');
time_legend = legend(panels(1), 'NumColumns', 4, 'Box', 'off');
time_legend.Layout.Tile = 'south';
labelPanels(panels);
saveFigure(figure_ellipses, fullfile(out_folder, 'ellipsoids'));

%% Printed checks
% One covariance taken apart: its eigenvalues are the squared semi-axes.
t = fix_indices(1);
fprintf('Sample %.2f h, %d satellites. P [m^2] in rotating axes:\n', hours(t), ...
        fix.satellite_count(t));
disp(fix.covariance_m2(:, :, t));
fprintf(['sqrt(eig(P)) = %.1f, %.1f, %.1f m; ', ...
         'major axis %.1f deg from the Earth line.\n'], semi_axes_m(:, t), ...
        major_angle_deg(t));
fprintf('Day: fix in %.0f%% of samples; median semi-axes %.0f, %.0f, %.0f m; ', ...
        100 * mean(has_fix), median(semi_axes_m(:, has_fix), 2));
fprintf('median major-axis angle %.1f deg.\n', median(major_angle_deg(has_fix)));

function figure_handle = publicationFigure(width_cm, height_cm, font_size)
    % An invisible white figure of the given size [cm] in one font size.
    figure_handle = figure('Visible', 'off', 'Units', 'centimeters', ...
                           'Position', [2 2 width_cm height_cm], 'Color', 'w');
    theme(figure_handle, 'light');
    set(figure_handle, 'DefaultAxesFontSize', font_size, ...
        'DefaultTextFontSize', font_size, 'DefaultLegendFontSize', font_size);
end

function labelPanels(panels)
    % Bold (a), (b), (c) in the top-left corner of each panel.
    for k = 1:numel(panels)
        text(panels(k), 0.01, 0.97, "(" + char('a' + k - 1) + ")", ...
             'Units', 'normalized', 'FontWeight', 'bold', ...
             'VerticalAlignment', 'top');
    end
end

function saveFigure(figure_handle, base_path)
    % A 300 dpi PNG to view and a vector PDF to print.
    exportgraphics(figure_handle, base_path + ".png", 'Resolution', 300);
    exportgraphics(figure_handle, base_path + ".pdf", 'ContentType', 'vector');
end

function shadeNoFix(target, no_fix_hours, step_hours, grey)
    % Grey bands over the samples with no fix, behind the data.
    limits = ylim(target);
    for hour = no_fix_hours
        patch(target, hour + [-0.5, 0.5, 0.5, -0.5] * step_hours, ...
              limits([1 1 2 2]), grey, 'EdgeColor', 'none', ...
              'HandleVisibility', 'off');
    end
    ylim(target, limits);
    target.Children = flipud(target.Children);
end
