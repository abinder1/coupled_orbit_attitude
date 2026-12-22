% Copyright (c) 2026 Andrew Binder

function result = circularContinuationDemo()
    % CIRCULARCONTINUATIONDEMO Visualize continuation on the circular fixture.
    %   result = circularContinuationDemo() uses one corrected halo revolution
    %   with four patches. It compares the continuation to its reference and
    %   independently propagates the endpoint trajectories at epsilon 0 and 1.
    %   It prints the fixed continuation step and segment tolerance it uses;
    %   the independent endpoint arcs use tighter tolerances.
    %   This uses the synthetic circular test fixture, not DE440.
    %   Figures follow plot_modes below; saved ones go to runs/ephemeris_halo/.
    %   Clears its local workspace and the command window, and closes figures.
    clear;
    clc;
    close('all');

    experiment_folder = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(experiment_folder));
    addpath(experiment_folder, fullfile(root, 'toolbox'), ...
            fullfile(root, 'tests', 'support'), ...
            fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
    % Each figure is "off", "show" (on screen), "save" (to file, hidden) or "both".
    options.plot_modes = struct('continuation', "show");
    options.output_folder = coa.figures.outputFolder("ephemeris_halo");
    coa.figures.checkModes(options.plot_modes, fieldnames(options.plot_modes));

    fprintf('Preparing the circular-fixture halo reference...\n');
    [parameters, mu] = testInputs.circularEphemerisInputs();
    config = coa.sim.ScenarioConfig();
    [halo, period] = coa.orbit.correctHalo(config.halo_state, config.halo_period, mu);
    % One revolution in three segments, starting at solver time 0.
    revolutions = 1;
    per_revolution = 3;
    start_time = 0;
    reference = coa.shooting.discretizeReference(halo, period, revolutions, ...
                                                 per_revolution, start_time, ...
                                                 parameters);
    variables = coa.shooting.packVariables(reference);
    continuation = struct('step_control', 'fixed', 'initial_step', 0.2, ...
                          'max_steps', 10, ...
                          'progress_fn', @reportProgress);
    segment = struct('ode', odeset('RelTol', 1e-10, 'AbsTol', 1e-10));
    fprintf(['Starting fixed-step continuation: epsilon 0 to 1, step %g, ', ...
             'segment tolerance %g.\n'], continuation.initial_step, ...
            odeget(segment.ode, 'RelTol'));
    result = coa.shooting.continueHomotopy(reference, parameters, ...
                                           'continuation', continuation, ...
                                           'segment', segment);
    if ~result.converged
        error('circularContinuationDemo:NotConverged', ...
              'Circular continuation stopped: %s.', result.reason);
    end

    % On this fixture the CR3BP and ephemeris models agree, so the path should
    % stay at the reference; deviation measures how far it drifts.
    unknowns = [result.path.unknowns];
    deviation = max(abs(unknowns(1:numel(variables), :) - variables), [], 1);

    % Independent endpoint arcs at epsilon 0 and 1 from the first patch.
    times = linspace(reference.epochs(1), reference.epochs(end), 500);
    reference_arc = propagateArc(reference.states(:, 1), times, 0, parameters);
    final_arc = propagateArc(result.patches.states(:, 1), times, 1, parameters);
    arc_difference = max(abs(final_arc - reference_arc), [], 'all');

    fprintf('Circular fixture: %d patches, %d accepted steps, epsilon %.12f\n', ...
            size(reference.states, 2), numel(result.path) - 1, ...
            result.path(end).epsilon);
    fprintf('Maximum shooting-variable deviation %.3e; arc difference %.3e\n', ...
            max(deviation), arc_difference);
    plotContinuation(reference, result, reference_arc, final_arc, deviation, options);

    result.reference = reference;
    result.reference_arc = reference_arc;
    result.final_arc = final_arc;
    result.maximum_deviation = max(deviation);
    result.arc_difference = arc_difference;
end

function reportProgress(event)
    % Print each continuation attempt.
    if event.accepted
        status = 'accepted';
    else
        status = char(event.reason);
    end
    fprintf('Attempt %3d: epsilon = % .9f, step = %.3g, iterations = %d (%s)\n', ...
            event.attempt, event.epsilon, event.step, event.iterations, status);
    drawnow;
end

function arc = propagateArc(state, times, epsilon, parameters)
    % Independent propagation sampled at times, for the endpoint comparison.
    options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
    solution = ephemerisHaloSupport.propagate([times(1), times(end)], state, ...
                                              epsilon, parameters, options);
    arc = deval(solution, times);
end

function plotContinuation(reference, result, reference_arc, final_arc, deviation, ...
                          options)
    % Reference and final arcs, the epsilon path, and the deviation per step.
    if string(options.plot_modes.continuation) == "off"
        return
    end
    fig = coa.figures.create(options.plot_modes.continuation, ...
                             'Name', 'Circular-fixture continuation', 'Color', 'w');
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(layout);
    hold(ax, 'on');
    plot3(ax, reference_arc(1, :), reference_arc(2, :), reference_arc(3, :), ...
          'k-', 'LineWidth', 2, 'DisplayName', 'Reference, epsilon = 0');
    plot3(ax, final_arc(1, :), final_arc(2, :), final_arc(3, :), ...
          'b--', 'LineWidth', 1.2, 'DisplayName', 'Continued, epsilon = 1');
    scatter3(ax, reference.states(1, :), reference.states(2, :), ...
             reference.states(3, :), 35, 'r', 'filled', ...
             'DisplayName', 'Reference patches');
    axis(ax, 'equal');
    grid(ax, 'on');
    view(ax, 3);
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    zlabel(ax, 'z');
    title(ax, 'Independent endpoint trajectories');
    legend(ax, 'Location', 'best');

    epsilon = [result.path.epsilon];
    ax = nexttile(layout);
    plot(ax, 0:numel(epsilon) - 1, epsilon, '-o', 'MarkerSize', 3);
    grid(ax, 'on');
    xlabel(ax, 'Accepted step');
    ylabel(ax, 'epsilon');
    title(ax, 'Continuation reaches the target');

    ax = nexttile(layout);
    floor_value = max(eps, max(deviation) * 1e-3);
    deviation(deviation == 0) = floor_value;
    semilogy(ax, epsilon, deviation, '-o', 'MarkerSize', 3);
    hold(ax, 'on');
    % The largest drift ContinueHomotopyTest accepts on this fixture.
    invariance_gate = 1e-9;
    yline(ax, invariance_gate, 'r--', 'Gate');
    grid(ax, 'on');
    xlabel(ax, 'epsilon');
    ylabel(ax, 'Max variable displacement');
    title(ax, 'Reference invariance (zeros shown at floor)');

    ax = nexttile(layout);
    norms = result.log.residual_norm;
    floor_value = max(eps, max(norms) * 1e-3);
    norms(norms == 0) = floor_value;
    semilogy(ax, result.log.epsilon, norms, '-o', 'MarkerSize', 3);
    grid(ax, 'on');
    xlabel(ax, 'Predictor epsilon');
    ylabel(ax, 'Corrector residual infinity norm');
    title(ax, 'KKT and arclength residual');
    title(layout, 'Synthetic circular fixture: one halo revolution');
    coa.figures.finish(fig, options, 'continuation');
end
