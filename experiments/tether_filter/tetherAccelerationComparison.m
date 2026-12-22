% Copyright (c) 2026 Andrew Binder

% tetherAccelerationComparison
%   Propagate the filter demo's ephemeris truth in pulsating coordinates, map
%   it to fixed-scale rotating coordinates, and compare the ephemeris with
%   the filter's model at the same states and times. The filter's model
%   (coa.orbit.pulsatingEarthMoon) keeps only the Earth's and Moon's
%   point-mass gravity, in the same moving frame, so the difference is what
%   the filter leaves out: chiefly the Sun's tide. The accelerations are of
%   the rotating coordinates, frame-motion terms included, not gravity alone.
%
%   Free-body accelerations are shown for each body, their mass-weighted
%   tether center of mass, and body 2 relative to body 1. The truth trajectory
%   itself still includes tether coupling.
%   Differences are ephemeris minus filter model, in m/s^2. The script does not
%   propagate the filter or run Monte Carlo trials. It requires the same local
%   DE440 configuration as tetherFilterDemo. The figure follows plot_modes
%   below; saved, it goes to runs/tether_filter/<timestamp>.

%% Setup and ephemeris truth propagation

clear;
clc;
close('all');
experiment_folder = fileparts(mfilename('fullpath'));
root_folder = fullfile(experiment_folder, '..', '..');
addpath(experiment_folder);
addpath(fullfile(root_folder, 'toolbox'));
addpath(fullfile(root_folder, 'external', 'ephem_integrator', 'toolbox'));
import tetherFilterSupport.*

% Each figure is "off", "show" (on screen), "save" (to file, hidden) or "both".
options.plot_modes = struct('accelerations', "show");
options.output_folder = coa.figures.outputFolder("tether_filter");
coa.figures.checkModes(options.plot_modes, fieldnames(options.plot_modes));

% Same truth as tetherFilterDemo, without the filter.
config = coa.sim.ScenarioConfig();
parameters = coa.sim.loadEphemeris(config, coa.sim.ephemerisConfigPath());
initial_state = coa.sim.makeInitialEstimate(config, parameters);
scenario = coa.sim.propagateScenario(initial_state, config, parameters);

%% Evaluate both models along the same truth trajectory

% Every other fine-grid sample forms the approximately one-minute grid.
intervals = ceil(config.duration_s / coa.util.secondsPerMinute());
spacing.coarse_s = config.duration_s / intervals;
spacing.fine_s = spacing.coarse_s / 2;
time = linspace(0, config.duration, 2 * intervals + 1);
truth = coa.sim.reportingStates(time, deval(scenario.truth_solution, time), ...
                                parameters);
sample_count = numel(time);
comparison = compareAccelerations(config, parameters, time, truth);
fprintf('DE440 mass ratio: %.12g\n', comparison.mu);

%% Summarize and plot acceleration differences

% Odd samples form the spacing.coarse_s grid; all samples form the
% spacing.fine_s grid.
coarse = 1:2:sample_count;
reportComparison(comparison.ephemeris_free, comparison.model_free, comparison, ...
                 coarse, spacing);
plotComparison(comparison.ephemeris_free, comparison.model_free, comparison, ...
               coarse, config, options);

function reportComparison(ephemeris, model, comparison, coarse, spacing)
    % Print peak and time-RMS free-body mismatch per group on the coarse and
    % fine grids, whose sample spacings in seconds are spacing.coarse_s and
    % spacing.fine_s. ephemeris and model are [component, group, sample] in m/s^2.
    delta = ephemeris - model;
    time = comparison.time_seconds;
    fprintf('\nFree-body acceleration mismatch (ephemeris - filter model) [m/s^2]\n');
    coarse_label = sprintf('%.4g s', spacing.coarse_s);
    fine_label = sprintf('%.4g s', spacing.fine_s);
    fprintf('%-25s %12s %12s %12s %12s\n', 'Group', ...
            "Peak " + coarse_label, "Peak " + fine_label, ...
            "RMS " + coarse_label, "RMS " + fine_label);
    for group = 1:numel(comparison.labels)
        magnitude = vecnorm(reshape(delta(:, group, :), 3, []));

        % Time RMS: sqrt of the trapezoid-rule mean of |delta|^2.
        rms_coarse = sqrt(trapz(time(coarse), magnitude(coarse).^2) / ...
                          (time(end) - time(1)));
        rms_fine = sqrt(trapz(time, magnitude.^2) / (time(end) - time(1)));
        fprintf('%-25s %12.4g %12.4g %12.4g %12.4g\n', ...
                comparison.labels(group), max(magnitude(coarse)), ...
                max(magnitude), rms_coarse, rms_fine);
    end
end

function plotComparison(ephemeris, model, comparison, coarse, config, options)
    % Plot free-body signed components (left) and magnitudes (right) per
    % group on the coarse grid, with dotted lines at the measurement updates;
    % options.plot_modes.accelerations sets the plot mode.
    if string(options.plot_modes.accelerations) == "off"
        return
    end
    time = comparison.time_seconds(coarse) / coa.util.secondsPerMinute();
    updates = tetherFilterSupport.toMinutes(config.measurement_times, config);
    fig = coa.figures.create(options.plot_modes.accelerations, ...
                             'Name', 'Free-body acceleration comparison', ...
                             'Color', 'w', 'Position', [50, 50, 1300, 900]);
    colororder(fig, coa.figures.palette().series);
    layout = tiledlayout(fig, numel(comparison.labels), 2, ...
                         'TileSpacing', 'compact', 'Padding', 'compact');
    for group = 1:numel(comparison.labels)
        eph = reshape(ephemeris(:, group, coarse), 3, []);
        filter_model = reshape(model(:, group, coarse), 3, []);
        delta = eph - filter_model;

        ax = nexttile(layout);
        plot(ax, time, delta');
        hold(ax, 'on');
        xline(ax, updates, ':', 'HandleVisibility', 'off');
        grid(ax, 'on');
        title(ax, comparison.labels(group) + " signed mismatch");
        ylabel(ax, 'Acceleration [m/s^2]');
        if group == 1
            legend(ax, {'x', 'y', 'z'}, 'Location', 'best');
        end

        ax = nexttile(layout);
        plot(ax, time, vecnorm(eph), time, vecnorm(filter_model), ...
             time, vecnorm(delta));
        hold(ax, 'on');
        xline(ax, updates, ':', 'HandleVisibility', 'off');
        grid(ax, 'on');
        title(ax, comparison.labels(group) + " magnitudes");
        ylabel(ax, 'Acceleration [m/s^2]');
        if group == 1
            legend(ax, {'Ephemeris', 'Filter model', 'Difference'}, 'Location', 'best');
        end
    end

    xlabel(layout, 'Time [min]');
    title(layout, 'Free-body rotating-coordinate accelerations');
    coa.figures.finish(fig, options, 'accelerations');
end
