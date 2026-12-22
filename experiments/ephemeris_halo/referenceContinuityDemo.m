% Copyright (c) 2026 Andrew Binder

function result = referenceContinuityDemo(config_path)
    % REFERENCECONTINUITYDEMO Visualize a DE440-timed reference and its constraints.
    %   result = referenceContinuityDemo() discretizes one corrected CR3BP
    %   revolution into four segments with DE440 frame scales, plots the
    %   patches, continuity defects and sparse Jacobian, compares a
    %   Jacobian-vector product with independent state-only finite differences,
    %   and corrects a perturbed reference with the Gauss-Newton KKT system.
    %   Pass a DE440 JSON config path to override the default,
    %   coa.sim.ephemerisConfigPath().
    %   Requires the local DE440 files described in docs/guides/ephemeris_setup.md.
    %   Figures follow plot_modes below; saved ones go to runs/ephemeris_halo/.
    %   Clears its local workspace except config_path and the command window,
    %   and closes open figures.
    clearvars -except config_path;
    clc;
    close('all');

    experiment_folder = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(experiment_folder));
    addpath(experiment_folder, fullfile(root, 'toolbox'), ...
            fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
    if nargin < 1
        config_path = coa.sim.ephemerisConfigPath();
    end

    % Each figure is "off", "show" (on screen), "save" (to file, hidden) or "both".
    options.plot_modes = struct('reference', "show", 'correction', "show");
    options.output_folder = coa.figures.outputFolder("ephemeris_halo");
    coa.figures.checkModes(options.plot_modes, fieldnames(options.plot_modes));

    [halo, period, start_time, parameters] = correctedRevolution(config_path);
    revolutions = 1;
    per_revolution = 4;
    patches = coa.shooting.discretizeReference(halo, period, revolutions, ...
                                               per_revolution, start_time, ...
                                               parameters);
    variables = coa.shooting.packVariables(patches);
    [constraints, jacobian, epsilon_partial] = ...
        coa.shooting.continuityConstraints(variables, 0, ...
                                           struct('template', patches, ...
                                                  'parameters', parameters));

    [predicted, numerical] = directionalCheck(variables, patches, parameters, ...
                                              jacobian, epsilon_partial);

    % Each column of defects is one segment: six state rows, then the epoch.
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
    defects = struct('state', state_defects, 'epoch', epoch_defects);
    direction = struct('predicted', predicted, 'numerical', numerical);
    plotReference(patches, arcs, jacobian, defects, direction, options);

    correction = correctPerturbedReference(variables, patches, parameters, ...
                                           numel(constraints));
    fprintf('KKT correction: %d iterations, residual %.3e, constraint %.3e\n', ...
            correction.info.iterations, correction.info.final_residual, ...
            correction.final_info.constraint_norm);
    plotCorrection(patches, variables, correction, options);

    result = struct('patches', patches, 'variables', variables, ...
                    'constraints', constraints, 'jacobian', jacobian, ...
                    'epsilon_partial', epsilon_partial, ...
                    'predicted_direction', predicted, ...
                    'numerical_direction', numerical, ...
                    'directional_error', directional_error, 'arcs', {arcs}, ...
                    'initial_kkt', correction.initial, ...
                    'corrected_kkt', correction.corrected, ...
                    'correction_info', correction.info, ...
                    'final_kkt_info', correction.final_info);
end

function [halo, period, start_time, parameters] = correctedRevolution(config_path)
    % CORRECTEDREVOLUTION Corrected CR3BP halo and DE440 over one revolution.
    % Loads one revolution of DE440 plus a 5-day margin on each side, and
    % corrects the default halo at the DE440 mass ratio. period is in Kepler
    % time; start_time is the revolution's start in solver time.
    base = coa.sim.ScenarioConfig();
    period_guess = base.halo_period;
    margin = 5 * coa.util.secondsPerDay();
    origin = base.ephemeris_start_et - margin;
    window_seconds = period_guess * base.time_scale + 2 * margin;
    config = coa.sim.ScenarioConfig('ephemeris_start_et', origin, ...
                                    'duration_s', window_seconds);
    parameters = coa.sim.loadEphemeris(config, string(config_path));
    mu = coa.orbit.massRatioFromGm(parameters.force);
    [halo, period] = coa.orbit.correctHalo(config.halo_state, period_guess, mu);

    start_time = margin / config.time_scale;
end

function [predicted, numerical] = directionalCheck(variables, patches, parameters, ...
                                                   constraint_jacobian, epsilon_partial)
    % DIRECTIONALCHECK Constraint derivative along one direction, two ways.
    % predicted is Dc * d + dc/d_epsilon * d_epsilon; numerical is a central
    % difference of independent state-only constraints along the same
    % direction. Both are [7 * segments x 1].
    direction = sin((1:numel(variables)).');
    direction = direction / norm(direction);
    epsilon_direction = 0.4;
    step = 1e-5;
    [plus, ~] = stateOnlyConstraints(variables + step * direction, ...
                                     step * epsilon_direction, patches, parameters);
    [minus, ~] = stateOnlyConstraints(variables - step * direction, ...
                                      -step * epsilon_direction, patches, parameters);
    numerical = (plus - minus) / (2 * step);
    predicted = constraint_jacobian * direction + epsilon_partial * epsilon_direction;
end

function correction = correctPerturbedReference(variables, patches, parameters, ...
                                                constraint_count)
    % CORRECTPERTURBEDREFERENCE Correct a perturbed reference with the KKT system.
    % Uses continueHomotopy's weights (eq:hh-cost). correction holds the
    % initial and corrected KKT vectors, newtonCorrect's info, and the final
    % KKT Jacobian and residual info. Errors if the correction fails.
    variable_count = numel(variables);
    weights = coa.shooting.leastChangeWeights(size(patches.states, 2));
    problem = struct('reference', variables, 'weights', weights, ...
                     'template', patches, 'parameters', parameters, ...
                     'options', struct());
    initial = [variables + 1e-5 * sin((1:variable_count).'); ...
               zeros(constraint_count, 1)];
    residual_fn = @(z, epsilon) coa.shooting.kktResidual(z, epsilon, problem);
    [corrected, correction_info] = coa.shooting.newtonCorrect(residual_fn, initial, 0);
    if ~correction_info.converged
        error('referenceContinuityDemo:CorrectionFailed', ...
              'KKT correction did not converge: %s.', correction_info.reason);
    end

    [~, kkt_jacobian, ~, final_info] = residual_fn(corrected, 0);
    correction = struct('initial', initial, 'corrected', corrected, ...
                        'info', correction_info, 'kkt_jacobian', kkt_jacobian, ...
                        'final_info', final_info);
end

function [constraints, arcs] = stateOnlyConstraints(variables, epsilon, ...
                                                    template, parameters)
    % Continuity constraints and 100-sample arcs from independent propagations, without
    % the STM.
    patches = coa.shooting.unpackVariables(variables, template);
    layout = coa.shooting.internal.variableLayout(size(patches.states, 2));
    count = size(patches.states, 2) - 1;
    constraints = zeros(layout.constraint_count, 1);
    arcs = cell(1, count);
    options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    for k = 1:count
        start_time = patches.epochs(k);
        end_time = start_time + patches.durations(k);
        solution = ephemerisHaloSupport.propagate([start_time, end_time], ...
                                                  patches.states(:, k), epsilon, ...
                                                  parameters, options);
        arcs{k} = deval(solution, linspace(start_time, end_time, 100));
        constraints(layout.state_defects(:, k)) = ...
            solution.y(:, end) - patches.states(:, k + 1);
        constraints(layout.epoch_defects(k)) = end_time - patches.epochs(k + 1);
    end
end

function plotReference(patches, arcs, jacobian, defects, direction, options)
    % Patches and arcs, defects, the sparse Jacobian pattern, and the directional check.
    % defects holds the per-segment state and epoch defects; direction the
    % predicted and numerical directional derivatives.
    if string(options.plot_modes.reference) == "off"
        return
    end
    fig = coa.figures.create(options.plot_modes.reference, ...
                             'Name', 'Multiple shooting reference', 'Color', 'w');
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
    floor_value = max(realmin, max([defects.state, defects.epoch]) * 1e-3);
    state_plot = defects.state;
    state_plot(state_plot == 0) = floor_value;
    epoch_plot = defects.epoch;
    epoch_plot(epoch_plot == 0) = floor_value;
    semilogy(ax, 1:numel(arcs), state_plot, '-o', ...
             'DisplayName', 'State defect (2-norm)');
    semilogy(ax, 1:numel(arcs), epoch_plot, '-s', ...
             'DisplayName', 'Epoch defect (absolute)');
    % hold on keeps the axes linear, even for semilogy.
    set(ax, 'YScale', 'log');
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
    plot(ax, direction.predicted, '-o', 'DisplayName', 'Jacobian product');
    plot(ax, direction.numerical, '--x', 'DisplayName', 'State-only finite difference');
    grid(ax, 'on');
    xlabel(ax, 'Constraint component');
    ylabel(ax, 'Directional derivative');
    title(ax, 'Constraint derivative verification');
    legend(ax, 'Location', 'best');
    title(layout, 'DE440-timed CR3BP multiple-shooting reference');
    coa.figures.finish(fig, options, 'reference');
end

function plotCorrection(patches, reference, correction, options)
    % Perturbed and corrected patches, the KKT sparsity pattern, and the residual
    % history, from the correctPerturbedReference result correction.
    if string(options.plot_modes.correction) == "off"
        return
    end
    info = correction.info;
    final = correction.final_info;
    count = size(patches.states, 2);
    state_columns = coa.shooting.internal.variableLayout(count).states;
    initial_states = correction.initial(state_columns) - reference(state_columns);
    corrected_states = correction.corrected(state_columns) - reference(state_columns);
    fig = coa.figures.create(options.plot_modes.correction, ...
                             'Name', 'Multiple shooting KKT correction', 'Color', 'w');
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(layout);
    semilogy(ax, 0:info.iterations, max(info.residual_history, realmin), '-o');
    grid(ax, 'on');
    xlabel(ax, 'Accepted Newton steps');
    ylabel(ax, 'KKT residual infinity norm');
    title(ax, 'Corrector convergence');

    ax = nexttile(layout);
    hold(ax, 'on');
    semilogy(ax, 1:count, max(vecnorm(initial_states), realmin), '-o', ...
             'DisplayName', 'Perturbed');
    semilogy(ax, 1:count, max(vecnorm(corrected_states), realmin), '-s', ...
             'DisplayName', 'Corrected');
    set(ax, 'YScale', 'log');
    grid(ax, 'on');
    xlabel(ax, 'Patch');
    ylabel(ax, 'State displacement from reference');
    title(ax, 'Patch correction');
    legend(ax, 'Location', 'best');

    ax = nexttile(layout);
    axes(ax);
    spy(correction.kkt_jacobian);
    xlabel(ax, 'KKT unknown');
    ylabel(ax, 'KKT residual');
    title(ax, 'Sparse Gauss-Newton KKT matrix');

    ax = nexttile(layout);
    values = [final.constraint_norm, final.stationarity_norm];
    bar(ax, max(values, realmin));
    set(ax, 'YScale', 'log', 'XTick', 1:2, ...
        'XTickLabel', {'Continuity', 'Stationarity'});
    grid(ax, 'on');
    ylabel(ax, 'Infinity norm');
    title(ax, sprintf('Final cost %.3e', final.cost));
    title(layout, 'Fixed-epsilon multiple-shooting KKT correction');
    coa.figures.finish(fig, options, 'correction');
end
