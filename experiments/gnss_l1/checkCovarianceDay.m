% Copyright (c) 2026 Andrew Binder
%
% CHECKCOVARIANCEDAY One day of GNSS position covariance at Earth-Moon L1.
%   Simulates 2027-01-01 at 5 min steps (gnssL1Support.simulateWindow),
%   builds the 3x3 fix covariance at each sample in the rotating axes
%   (gnssL1Support.link.positionCovariance), and saves two figures to
%   test_results/gnss_l1_check/, one file per panel (_a, _b, ...), each as
%   a 300 dpi PNG, a vector PDF and a .fig to edit by hand:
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

% Semi-axes (largest first) and the major axis's angle to the Earth line.
principal = gnssL1Support.covariance.principalAxes(fix.covariance_m2);
semi_axes_m = principal.semi_axes_m;
major_angle_deg = principal.major_angle_deg;

%% Figure style: one file per panel at its print size, Okabe-Ito colors
STYLE = gnssL1Support.figures.style();
FULL_PANEL_CM = [STYLE.width_cm, STYLE.panel_height_cm];
HALF_PANEL_CM = [STYLE.half_width_cm, STYLE.panel_height_cm];
COLORS = STYLE.colors;
NO_FIX_GREY = STYLE.light_grey;

%% Figure 1: semi-axes, major-axis angle and count over the day
no_fix_hours = hours(~has_fix);
step_hours = STEP_S / SECONDS_PER_HOUR;

% The semi-axes carry a legend and several decades, so their panel is taller.
TALL_PANEL_CM = [STYLE.width_cm, 7.5];
axes_semi = gnssL1Support.figures.createPanel(TALL_PANEL_CM);
semi_lines = semilogy(axes_semi, hours, semi_axes_m, '.-', 'LineWidth', 1, ...
                      'MarkerSize', 5);
colororder(axes_semi, COLORS(1:3, :));
semi_decades = floor(log10(min(semi_axes_m(:)))):ceil(log10(max(semi_axes_m(:))));
ylim(axes_semi, 10.^semi_decades([1 end]));
set(axes_semi, 'YTick', 10.^semi_decades);
shadeNoFix(axes_semi, no_fix_hours, step_hours, NO_FIX_GREY);
ylabel(axes_semi, '1\sigma semi-axis, m');
legend(semi_lines, ["Major", "Intermediate", "Minor"], 'Location', 'best', ...
       'Orientation', 'horizontal');

axes_angle = gnssL1Support.figures.createPanel(FULL_PANEL_CM);
plot(axes_angle, hours, major_angle_deg, '.', 'Color', COLORS(1, :), 'MarkerSize', 6);
shadeNoFix(axes_angle, no_fix_hours, step_hours, NO_FIX_GREY);
ylim(axes_angle, [0, ceil(max(major_angle_deg))]);
ylabel(axes_angle, {'Major axis to', 'Earth line, deg'});

axes_count = gnssL1Support.figures.createPanel(FULL_PANEL_CM);
stairs(axes_count, hours, fix.satellite_count, 'k', 'LineWidth', 1);
shadeNoFix(axes_count, no_fix_hours, step_hours, NO_FIX_GREY);
yline(axes_count, gnssL1Support.studySettings().fix_satellites, ':', ...
      'Color', STYLE.dark_grey, 'LineWidth', 1);
ylim(axes_count, [0, max(fix.satellite_count) + 1]);
ylabel(axes_count, 'Trackable satellites');

panels = [axes_semi, axes_angle, axes_count];
linkaxes(panels, 'x');
xlim(axes_count, [0 24]);
set(panels, 'XTick', 0:3:24, 'Box', 'on', 'Layer', 'top', 'TickDir', 'out');
% The stack shares one time axis, so only the bottom panel names it.
xlabel(axes_count, 'Time since 2027-01-01 00:00 UTC, h');
gnssL1Support.figures.writePanels(panels, fullfile(out_folder, 'covariance_day'), ...
                                  'AlignPlotAreas', true);

%% Figure 2: 1-sigma ellipses on the rotating planes at four times of day
SHOWN_HOURS = 0:6:18;
METERS_PER_KM = 1000;
angles = linspace(0, 2 * pi, 361);
circle = [cos(angles); sin(angles)];
planes = {[1 2], [1 3], [2 3]};
axis_names = ["x", "y", "z"];
panels = gobjects(1, 3);
% Panel c spans the page so its legend fits beside it; a and b sit side by side.
panel_sizes_cm = {HALF_PANEL_CM, HALF_PANEL_CM, FULL_PANEL_CM};
for p = 1:3
    panels(p) = gnssL1Support.figures.createPanel(panel_sizes_cm{p});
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
    xlabel(panels(p), 'Position x, km');
    ylabel(panels(p), "Position " + axis_names(planes{p}(2)) + ", m");
end
xlabel(panels(3), 'Position y, m');
ylabel(panels(3), 'Position z, m');
% The same range on both axes of a square panel: true scale across the line.
yz_limit_m = max(abs([xlim(panels(3)), ylim(panels(3))]));
set(panels(3), 'XLim', yz_limit_m * [-1 1], 'YLim', yz_limit_m * [-1 1]);
axis(panels(3), 'square');
set(panels, 'Box', 'on', 'TickDir', 'out', 'XGrid', 'on', 'YGrid', 'on');
legend(panels(3), 'Location', 'eastoutside');
gnssL1Support.figures.writePanels(panels, fullfile(out_folder, 'ellipsoids'));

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
