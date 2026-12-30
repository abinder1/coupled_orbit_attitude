% Copyright (c) 2026 Andrew Binder
%
% CHECKCOVARIANCEYEAR The 2027 GNSS fixes at Earth-Moon L1 and one constant R.
%   Reads the year run (gnssL1Year, runs/gnss_l1/year_2027), prints every
%   number the GNSS noise supplement (docs/notes/gnss_l1_noise) quotes,
%   fits the smallest diagonal R in rotating axes that covers 90% of the
%   fixes (gnssL1Support.covariance.smallestDiagonal), checks the rounded
%   R and its noise density, and saves four figures to test_results/
%   gnss_l1_year/ (gnssL1Support.figures.year), one file per panel (_a,
%   _b, ...), each as a 300 dpi PNG, a vector PDF and a .fig:
%     year_history   daily bands of (a) the 1-sigma semi-axes, (b) the
%                    major axis's angle to the Earth line, (c) the
%                    trackable count, (d) the share of samples with a
%                    fix, with the 2027 lunar apogees from DE440
%     year_entries   the six upper-triangle entries of P as (a) per-axis
%                    sigmas and (b) correlation coefficients, daily bands
%     coverage       (a) the coverage ladder, (b) per-axis sigmas against
%                    the rounded R, (c) coverage month by month, with
%                    the 2027 lunar apogees from DE440
%     containment    the rounded R and a sample of fixes on the x-y plane
%   About 2 minutes. Needs the saved run, and EMFRAME_DE440_* in the
%   local config for the lunar apogees.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_folder = fullfile(root, 'test_results', 'gnss_l1_year');
if ~isfolder(out_folder)
    mkdir(out_folder);
end

%% The year
year_run = gnssL1Support.loadYear(fullfile(root, 'runs', 'gnss_l1', 'year_2027'));
fixes = year_run.covariance_m2(:, :, year_run.has_fix);
fix_month = year_run.month(year_run.has_fix);
principal = gnssL1Support.covariance.principalAxes(year_run.covariance_m2);
MONTHS = 1:12;
fprintf('Year run made at %s, %d s steps.\n', year_run.coa_revision, year_run.step_s);
fprintf('%d samples, %d with a fix (%.2f%%).\n', numel(year_run.has_fix), ...
        size(fixes, 3), 100 * mean(year_run.has_fix));
for m = MONTHS
    fprintf('  month %2d: fix in %.2f%% of samples\n', m, ...
            100 * mean(year_run.has_fix(year_run.month == m)));
end

%% The trackable count
FIX_SATELLITES = gnssL1Support.studySettings().fix_satellites;
fprintf('Trackable: mean %.2f, at most %d; share of samples with', ...
        mean(year_run.satellite_count), max(year_run.satellite_count));
for n = 0:FIX_SATELLITES - 1
    fprintf(' %d: %.2f%%,', n, 100 * mean(year_run.satellite_count == n));
end
fprintf(' %d or more: %.2f%%.\n', FIX_SATELLITES, ...
        100 * mean(year_run.satellite_count >= FIX_SATELLITES));
[~, busiest] = max(year_run.satellite_count);
fprintf('Most satellites (%d) on day %d.\n', max(year_run.satellite_count), ...
        year_run.day_of_year(busiest));

%% The shape of the fixes
semi_axes_m = principal.semi_axes_m(:, year_run.has_fix);
angle_deg = principal.major_angle_deg(year_run.has_fix);
axis_sigma_m = gnssL1Support.covariance.axisSigmas(fixes);
fprintf('Median semi-axes %.0f, %.0f, %.0f m; median axis sigmas x, y, z ', ...
        median(semi_axes_m, 2));
fprintf('%.0f, %.0f, %.0f m.\n', median(axis_sigma_m, 2));
fprintf(['Major semi-axis percentiles 50/90/99/100: ', ...
         '%.0f, %.0f, %.0f, %.0f m.\n'], ...
        prctile(semi_axes_m(1, :), [50 90 99 100]));
fprintf(['Major-axis angle to the Earth line: ', ...
         'median %.2f, 95%% %.2f, max %.2f deg.\n'], ...
        prctile(angle_deg, [50 95 100]));
LONG_M = 1e6;
METERS_PER_KM = 1000;
long_fix = semi_axes_m(1, :) > LONG_M;
fix_counts = year_run.satellite_count(year_run.has_fix);
fprintf('Fixes longer than %.0f km: %.2f%%, with %d to %d satellites.\n', ...
        LONG_M / METERS_PER_KM, 100 * mean(long_fix), min(fix_counts(long_fix)), ...
        max(fix_counts(long_fix)));
january = fix_month == 1;
fprintf('January: median semi-axes %.0f, %.0f, %.0f m.\n', ...
        median(semi_axes_m(:, january), 2));

%% The monthly rhythm
% Days when few samples have a fix, and the strongest periods of the
% daily median correlation between x and z (spectrum of the daily values).
LOW_FIX_SHARE = 0.8;
fix_share = accumarray(year_run.day_of_year(:), year_run.has_fix(:), [], @mean).';
fprintf('Days with a fix in under %.0f%% of samples: %s.\n', 100 * LOW_FIX_SHARE, ...
        strjoin(string(find(fix_share < LOW_FIX_SHARE)), ', '));
entries_m2 = reshape(year_run.covariance_m2, 9, []);
rho_xz = entries_m2(7, :) ./ sqrt(entries_m2(1, :) .* entries_m2(9, :));
rho_xz_daily = gnssL1Support.figures.year.dailyQuantiles(rho_xz, ...
                                                         year_run.day_of_year, 0.5);
PERIOD_COUNT = 3;
fprintf('Daily median rho_xz %.2f to %.2f; strongest periods %s days.\n', ...
        min(rho_xz_daily), max(rho_xz_daily), ...
        strjoin(compose('%.1f', strongestPeriods(rho_xz_daily, PERIOD_COUNT)), ', '));

%% The smallest diagonal R covering 90% of the fixes
COVERAGE = 0.9;
bound = gnssL1Support.covariance.smallestDiagonal(fixes, COVERAGE);
fprintf('\n%.0f%%: R = diag(%.6e, %.6e, %.6e) m^2, sigma %.0f, %.0f, %.0f m, ', ...
        100 * COVERAGE, diag(bound.covariance_m2), bound.sigma_m);
fprintf('covers %.3f%% of fixes.\n', 100 * bound.covered_fraction);

% Would a tilted R of the same coverage be smaller? Search shape and tilt.
tilted = smallestTilted(fixes, COVERAGE, bound.sigma_m);
fprintf(['Best tilted R: major axis %.2f deg off x, ', ...
         'volume %.4f of the diagonal R.\n'], ...
        tilted.angle_deg, sqrt(det(tilted.covariance_m2) / det(bound.covariance_m2)));

% The coverage ladder: the same fit at other coverages.
LADDER = [0.5, 0.6827, 0.8, 0.9, 0.95, 0.99, 0.9973, 1];
ladder_sigma_m = zeros(3, numel(LADDER));
for k = 1:numel(LADDER)
    rung = gnssL1Support.covariance.smallestDiagonal(fixes, LADDER(k));
    ladder_sigma_m(:, k) = rung.sigma_m;
    fprintf('  ladder %.2f%%: sigma %.0f, %.0f, %.0f m\n', 100 * LADDER(k), ...
            rung.sigma_m);
end

%% The rounded R and its noise density
% Rounded up to simple values, one sigma across the line for y and z; a
% larger diagonal R covers every fix the fitted one covers, and more.
SIGMA_ALONG_M = 70e3;
SIGMA_ACROSS_M = 800;
FIX_INTERVAL_S = 10;   % the Kalman-Bucy comparison's fix interval tau
chosen_sigma_m = [SIGMA_ALONG_M, SIGMA_ACROSS_M, SIGMA_ACROSS_M];
chosen_m2 = diag(chosen_sigma_m.^2);
chosen_covers = gnssL1Support.covariance.covers(chosen_m2, fixes);
fitted_covers = gnssL1Support.covariance.covers(bound.covariance_m2, fixes);
fprintf('\nRounded R = diag(%.4g, %.4g, %.4g) m^2 covers %.2f%% of fixes, ', ...
        diag(chosen_m2), 100 * mean(chosen_covers));
fprintf('%.2f%% of all samples.\n', ...
        100 * mean(chosen_covers) * mean(year_run.has_fix));
fprintf('Rounded sigmas over the median axis sigmas: %.1f, %.1f, %.1f.\n', ...
        chosen_sigma_m.' ./ median(axis_sigma_m, 2));
fprintf('Noise density R dt, dt = %d s: diag(%.4g, %.4g, %.4g) m^2 s.\n', ...
        FIX_INTERVAL_S, FIX_INTERVAL_S * diag(chosen_m2));
monthly = zeros(2, numel(MONTHS));
for m = MONTHS
    monthly(:, m) = 100 * [mean(fitted_covers(fix_month == m)); ...
                           mean(chosen_covers(fix_month == m))];
    fprintf('  month %2d: fitted R covers %.2f%%, rounded R %.2f%% of fixes\n', m, ...
            monthly(:, m));
end
axis_inside = axis_sigma_m <= chosen_sigma_m.';
fprintf(['Each axis sigma under the rounded R alone: ', ...
         'x %.2f%%, y %.2f%%, z %.2f%%.\n'], ...
        100 * mean(axis_inside, 2));

%% The lunar apogees of the year, from DE440 (Moon 301 from Earth 399)
MOON = 301;
EARTH = 399;
year_window_et = year_run.epochs_et([1 end]);
ephemeris = emframe.de440.readConfigured(coa.sim.ephemerisConfigPath());
moon_query = emframe.de440.prepareScalar(ephemeris, MOON, EARTH, year_window_et, 0);
apogees = gnssL1Support.lunarApogees(moon_query, year_window_et);
fprintf('\n%d lunar apogees:\n', numel(apogees.epochs_et));
J2000 = datetime(2000, 1, 1, 12, 0, 0);
for k = 1:numel(apogees.epochs_et)
    fprintf('  %s TDB  %.0f km\n', ...
            string(J2000 + seconds(apogees.epochs_et(k)), 'yyyy-MM-dd HH:mm'), ...
            apogees.distance_km(k));
end

%% Figures
gnssL1Support.figures.year.history(year_run, principal, apogees.epochs_et, ...
                                   fullfile(out_folder, 'year_history'));
gnssL1Support.figures.year.entries(year_run, fullfile(out_folder, 'year_entries'));
fit = struct('levels', LADDER, 'ladder_sigma_m', ladder_sigma_m, ...
             'coverage', COVERAGE, 'axis_sigma_m', axis_sigma_m, ...
             'chosen_sigma_m', chosen_sigma_m, 'monthly_percent', monthly, ...
             'lunar_apogee_et', apogees.epochs_et);
gnssL1Support.figures.year.coverage(fit, fullfile(out_folder, 'coverage'));
gnssL1Support.figures.year.containment(fixes, chosen_sigma_m, ...
                                       fullfile(out_folder, 'containment'));

function periods_days = strongestPeriods(daily, count)
    % The count periods [days] of largest power in a daily series, its mean
    % removed; a day with no value counts as the mean.
    daily = daily - mean(daily, 'omitnan');
    daily(isnan(daily)) = 0;
    days = numel(daily);
    power = abs(fft(daily)).^2;
    [~, order] = sort(power(2:floor(days / 2)), 'descend');
    periods_days = days ./ order(1:count);
end

function tilted = smallestTilted(fixes, coverage, start_sigma_m)
    % Least-volume R of any tilt (about y, then z) covering the coverage.
    SEARCH_OPTIONS = optimset('MaxFunEvals', 4000, 'MaxIter', 4000, ...
                              'TolX', 1e-8, 'TolFun', 1e-10);
    needed = ceil(coverage * size(fixes, 3));
    start = [log(start_sigma_m(:).^2); 0; 0];
    best = fminsearch(@(p) logVolume(p, fixes, needed), start, SEARCH_OPTIONS);
    [~, tilted.covariance_m2] = logVolume(best, fixes, needed);
    [vectors, values] = eig(tilted.covariance_m2, 'vector');
    [~, largest] = max(values);
    tilted.angle_deg = acosd(min(1, abs(vectors(1, largest))));
end

function [value, bound_m2] = logVolume(parameters, fixes, needed)
    % log det of the covering R for log variances and two tilts [rad].
    turn_y = [cos(parameters(4)), 0, sin(parameters(4)); 0, 1, 0; ...
              -sin(parameters(4)), 0, cos(parameters(4))];
    turn_z = [cos(parameters(5)), -sin(parameters(5)), 0; ...
              sin(parameters(5)), cos(parameters(5)), 0; 0, 0, 1];
    turn = turn_z * turn_y;
    shape_m2 = turn * diag(exp(parameters(1:3))) * turn.';
    ratio = sort(gnssL1Support.covariance.largestRatio(shape_m2, fixes));
    bound_m2 = ratio(needed) * shape_m2;
    value = log(ratio(needed)) * 3 + sum(parameters(1:3));
end
