% Copyright (c) 2026 Andrew Binder

function result = referenceContinuityDemo(config_path)
    % REFERENCECONTINUITYDEMO Visualize a DE440-timed reference and its constraints.
    %   result = referenceContinuityDemo() discretizes one corrected CR3BP
    %   revolution into four segments with DE440 frame scales, plots the
    %   patches, continuity defects and sparse Jacobian, and compares a
    %   Jacobian-vector product with independent state-only finite differences.
    %   Pass a DE440 JSON config path to override the tether-filter default.
    %   Requires the local DE440 files described in docs/guides/ephemeris_setup.md.
    %   Clears its local workspace except config_path and the command window,
    %   and closes open figures.
    clearvars -except config_path;
    clc;
    close('all');

    experiment_folder = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(experiment_folder));
    if nargin < 1
        config_path = fullfile(root, 'experiments', 'tether_filter', ...
                               'ephemeris-truth-config.json');
    end
    addpath(fullfile(root, 'toolbox'), ...
            fullfile(root, 'external', 'ephem_integrator', 'toolbox'));

    base = coa.sim.ScenarioConfig();
    period_guess = 2.78261469;
    margin = 5 * 86400;
    origin = base.ephemeris_start_et - margin;
    window_seconds = period_guess * base.time_scale + 2 * margin;
    config = coa.sim.ScenarioConfig('ephemeris_start_et', origin, ...
                                    'duration_s', window_seconds);
    parameters = coa.sim.loadEphemeris(config, string(config_path));
    force = parameters.force;
    mu = force.moon_gm / (force.earth_gm + force.moon_gm);
    [halo, period] = coa.orbit.correctHalo(config.halo_state, period_guess, mu);
    start_time = margin / config.time_scale;
    patches = coa.shooting.discretizeReference(halo, period, 1, 4, ...
                                               start_time, parameters);
    variables = coa.shooting.packVariables(patches);
    [constraints, jacobian, epsilon_partial] = ...
        coa.shooting.continuityConstraints(variables, 0, patches, parameters);

    direction = sin((1:numel(variables)).');
    direction = direction / norm(direction);
    epsilon_direction = 0.4;
    step = 1e-5;
    [plus, ~] = stateOnlyConstraints(variables + step * direction, ...
                                     step * epsilon_direction, patches, parameters);
    [minus, ~] = stateOnlyConstraints(variables - step * direction, ...
                                      -step * epsilon_direction, patches, parameters);
    numerical = (plus - minus) / (2 * step);
    predicted = jacobian * direction + epsilon_partial * epsilon_direction;
    [~, arcs] = stateOnlyConstraints(variables, 0, patches, parameters);
    defects = reshape(constraints, 7, []);
    state_defects = vecnorm(defects(1:6, :), 2, 1);
    epoch_defects = abs(defects(7, :));
    directional_error = norm(predicted - numerical, Inf);
    fprintf('Reference: %d patches, Kepler time %.12f\n', ...
            size(patches.states, 2), patches.kepler_times(end));
    fprintf('Maximum state defect %.3e; epoch defect %.3e\n', ...
            max(state_defects), max(epoch_defects));
    fprintf('Constraint directional derivative error (infinity norm): %.3e\n', ...
            directional_error);
    plotReference(patches, arcs, jacobian, state_defects, epoch_defects, ...
                  predicted, numerical);
    result = struct('patches', patches, 'variables', variables, ...
                    'constraints', constraints, 'jacobian', jacobian, ...
                    'epsilon_partial', epsilon_partial, ...
                    'predicted_direction', predicted, ...
                    'numerical_direction', numerical, ...
                    'directional_error', directional_error, 'arcs', {arcs});
end

function [constraints, arcs] = stateOnlyConstraints(variables, epsilon, ...
                                                    template, parameters)
    patches = coa.shooting.unpackVariables(variables, template);
    count = size(patches.states, 2) - 1;
    constraints = zeros(7 * count, 1);
    arcs = cell(1, count);
    options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    rhs = @(time, state) ...
        coa.shooting.homotopyDynamics(time, state, epsilon, parameters);
    for k = 1:count
        start_time = patches.epochs(k);
        end_time = start_time + patches.durations(k);
        solution = ode113(rhs, [start_time, end_time], patches.states(:, k), options);
        if solution.x(end) ~= end_time
            error('referenceContinuityDemo:IncompletePropagation', ...
                  'State propagation did not reach the segment end.');
        end
        arcs{k} = deval(solution, linspace(start_time, end_time, 100));
        rows = 7 * (k - 1) + (1:6);
        constraints(rows) = solution.y(:, end) - patches.states(:, k + 1);
        constraints(7 * k) = end_time - patches.epochs(k + 1);
    end
end

function plotReference(patches, arcs, jacobian, state_defects, epoch_defects, ...
                       predicted, numerical)
    fig = figure('Name', 'Multiple shooting reference', 'Color', 'w');
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(layout);
    hold(ax, 'on');
    colors = lines(numel(arcs));
    for k = 1:numel(arcs)
        plot3(ax, arcs{k}(1, :), arcs{k}(2, :), arcs{k}(3, :), ...
              'Color', colors(k, :), 'LineWidth', 1.4);
    end
    scatter3(ax, patches.states(1, :), patches.states(2, :), patches.states(3, :), ...
             35, 'k', 'filled');
    axis(ax, 'equal');
    grid(ax, 'on');
    view(ax, 3);
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    zlabel(ax, 'z');
    title(ax, 'Reference arcs and patch states');

    ax = nexttile(layout);
    hold(ax, 'on');
    floor_value = max(realmin, max([state_defects, epoch_defects]) * 1e-3);
    state_plot = state_defects;
    state_plot(state_plot == 0) = floor_value;
    epoch_plot = epoch_defects;
    epoch_plot(epoch_plot == 0) = floor_value;
    semilogy(ax, 1:numel(arcs), state_plot, '-o', ...
             'DisplayName', 'State defect (2-norm)');
    semilogy(ax, 1:numel(arcs), epoch_plot, '-s', ...
             'DisplayName', 'Epoch defect (absolute)');
    grid(ax, 'on');
    xlabel(ax, 'Segment');
    ylabel(ax, 'Continuity defect');
    title(ax, 'Reference continuity (zeros shown at floor)');
    legend(ax, 'Location', 'best');

    ax = nexttile(layout);
    axes(ax);
    spy(jacobian);
    xlabel(ax, 'Shooting variable');
    ylabel(ax, 'Constraint');
    title(ax, 'Sparse constraint Jacobian');

    ax = nexttile(layout);
    hold(ax, 'on');
    plot(ax, predicted, '-o', 'DisplayName', 'Jacobian product');
    plot(ax, numerical, '--x', 'DisplayName', 'State-only finite difference');
    grid(ax, 'on');
    xlabel(ax, 'Constraint component');
    ylabel(ax, 'Directional derivative');
    title(ax, 'Constraint derivative verification');
    legend(ax, 'Location', 'best');
    title(layout, 'DE440-timed CR3BP multiple-shooting reference');
end
