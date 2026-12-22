% Copyright (c) 2026 Andrew Binder

function result = homotopySegmentDemo(config_path)
    % HOMOTOPYSEGMENTDEMO Visualize a real-DE440 segment and its partials.
    %   result = homotopySegmentDemo() loads the tether-filter DE440 config,
    %   propagates one segment, segment_days long, at epsilon = 0, 0.5 and 1,
    %   and compares the epsilon = 1 segment sensitivities with independent
    %   state-only central differences. Pass a DE440 JSON config path to
    %   override the default.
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
    addpath(experiment_folder, fullfile(root, 'toolbox'), ...
            fullfile(root, 'external', 'ephem_integrator', 'toolbox'));

    % The margin covers the independent shifted-epoch validation integrations.
    segment_days = 1.4;
    base = coa.sim.ScenarioConfig();
    day_s = coa.util.secondsPerDay();
    margin = 0.1 * day_s;
    origin = base.ephemeris_start_et - margin;
    window_seconds = segment_days * day_s + 2 * margin;
    config = coa.sim.ScenarioConfig('ephemeris_start_et', origin, ...
                                    'duration_s', window_seconds);
    parameters = coa.sim.loadEphemeris(config, string(config_path));
    start_time = margin / config.time_scale;
    duration = segment_days * day_s / config.time_scale;
    frame = coa.frame.scales(start_time, parameters);
    [state_0, ~] = coa.orbit.correctHalo(config.halo_state, config.halo_period, ...
                                         frame.mu);

    % Convert the CR3BP velocity from Kepler time to solver time.
    state_0(4:6) = frame.rate * state_0(4:6);
    ode_options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);

    tic;
    segment = coa.shooting.propagateSegment(start_time, duration, state_0, ...
                                            1, parameters);
    elapsed = toc;
    samples = linspace(start_time, start_time + duration, 400);
    epsilons = [0, 0.5, 1];
    trajectories = zeros(6, numel(samples), numel(epsilons));
    for k = 1:numel(epsilons)
        solution = integrateState(start_time, duration, state_0, epsilons(k), ...
                                  parameters, ode_options);
        trajectories(:, :, k) = deval(solution, samples);
    end

    numerical = finiteDifferencePartials(start_time, duration, state_0, ...
                                         parameters, ode_options);

    computed = [segment.stm, segment.d_depsilon, ...
                segment.d_dduration, segment.d_dstart];
    errors = vecnorm(computed - numerical, 2, 1);

    fprintf('DE440 %g-day epsilon = 1 segment: %.3f s\n', segment_days, elapsed);
    fprintf('Partial errors (2-norm): STM max %.3e, epsilon %.3e, ', ...
            max(errors(1:6)), errors(7));
    fprintf('duration %.3e, start epoch %.3e\n', errors(8), errors(9));
    plotComparison(trajectories, epsilons, computed, numerical, errors, segment_days);

    result = struct('segment', segment, 'state_0', state_0, ...
                    'start_time', start_time, 'duration', duration, ...
                    'sample_times', samples, 'epsilons', epsilons, ...
                    'trajectories', trajectories, 'computed_partials', computed, ...
                    'numerical_partials', numerical, 'partial_errors', errors, ...
                    'elapsed_seconds', elapsed);
end

function numerical = finiteDifferencePartials(start_time, duration, state_0, ...
                                              parameters, ode_options)
    % FINITEDIFFERENCEPARTIALS Independent central differences of the final state.
    % numerical is [6 x 9], one column per partial: six STM columns, then
    % epsilon, duration and start epoch, all at epsilon = 1.
    step = 1e-5;
    numerical = zeros(6, 9);
    for k = 1:6
        delta = zeros(6, 1);
        delta(k) = step;
        plus = finalState(start_time, duration, state_0 + delta, 1, ...
                          parameters, ode_options);
        minus = finalState(start_time, duration, state_0 - delta, 1, ...
                           parameters, ode_options);
        numerical(:, k) = (plus - minus) / (2 * step);
    end
    plus = finalState(start_time, duration, state_0, 1 + step, ...
                      parameters, ode_options);
    minus = finalState(start_time, duration, state_0, 1 - step, ...
                       parameters, ode_options);
    numerical(:, 7) = (plus - minus) / (2 * step);
    plus = finalState(start_time, duration + step, state_0, 1, parameters, ...
                      ode_options);
    minus = finalState(start_time, duration - step, state_0, 1, parameters, ...
                       ode_options);
    numerical(:, 8) = (plus - minus) / (2 * step);
    epoch_step = 2e-5;
    plus = finalState(start_time + epoch_step, duration, state_0, 1, ...
                      parameters, ode_options);
    minus = finalState(start_time - epoch_step, duration, state_0, 1, ...
                       parameters, ode_options);
    numerical(:, 9) = (plus - minus) / (2 * epoch_step);
end

function final = finalState(start_time, duration, state, epsilon, parameters, options)
    % Final state of an independent propagation.
    solution = integrateState(start_time, duration, state, epsilon, ...
                              parameters, options);
    final = solution.y(:, end);
end

function solution = integrateState(start_time, duration, state, epsilon, ...
                                   parameters, options)
    % Independent ode113 propagation over one segment.
    solution = ephemerisHaloSupport.propagate([start_time, start_time + duration], ...
                                              state, epsilon, parameters, options);
end

function plotComparison(trajectories, epsilons, computed, numerical, errors, ...
                        segment_days)
    % Trajectories at three epsilons, the computed and numerical partials, and their
    % column errors. trajectories(:, :, k) is the propagation at epsilons(k), over
    % a segment segment_days long.
    labels = {'x0', 'y0', 'z0', 'vx0', 'vy0', 'vz0', 'epsilon', 'duration', 'epoch'};
    state_labels = {'x', 'y', 'z', 'vx', 'vy', 'vz'};
    colors = [0, 0.447, 0.698; 0, 0.619, 0.451; 0.835, 0.369, 0];
    fig = figure('Name', 'Real-DE440 homotopy segment', 'Color', 'w');
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(layout);
    hold(ax, 'on');
    for k = 1:numel(epsilons)
        plot3(ax, trajectories(1, :, k), trajectories(2, :, k), ...
              trajectories(3, :, k), 'Color', colors(k, :), 'LineWidth', 1.4, ...
              'DisplayName', sprintf('epsilon = %.1f', epsilons(k)));
    end
    axis(ax, 'equal');
    grid(ax, 'on');
    view(ax, 3);
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    zlabel(ax, 'z');
    title(ax, sprintf('%g-day pulsating-frame segment', segment_days));
    legend(ax, 'Location', 'best');

    scale = max(abs([computed(:); numerical(:)]));
    ax = nexttile(layout);
    imagesc(ax, computed);
    clim(ax, [-scale, scale]);
    labelMatrix(ax, labels, state_labels, 'Segment sensitivities');
    ax = nexttile(layout);
    imagesc(ax, numerical);
    clim(ax, [-scale, scale]);
    labelMatrix(ax, labels, state_labels, 'Independent finite differences');
    ax = nexttile(layout);
    semilogy(ax, 1:9, max(errors, realmin), '-o', 'LineWidth', 1.4);
    grid(ax, 'on');
    xticks(ax, 1:9);
    xticklabels(ax, labels);
    xtickangle(ax, 45);
    ylabel(ax, '2-norm of difference');
    title(ax, 'Sensitivity agreement by column');
    title(layout, 'Homotopy segment and finite-difference verification');
end

function labelMatrix(ax, labels, state_labels, plot_title)
    % Axis labels and title for a 6-by-9 partials image.
    xticks(ax, 1:9);
    xticklabels(ax, labels);
    xtickangle(ax, 45);
    yticks(ax, 1:6);
    yticklabels(ax, state_labels);
    xlabel(ax, 'Perturbed input');
    ylabel(ax, 'Final state component');
    title(ax, plot_title);
    colorbar(ax);
end
