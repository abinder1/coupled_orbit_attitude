% Copyright (c) 2026 Andrew Binder

function result = pseudoArclengthDemo()
    % PSEUDOARCLENGTHDEMO Compare fixed and adaptive continuation at a fold.
    %   result = pseudoArclengthDemo() runs coa.shooting.pseudoArclength in
    %   fixed and adaptive step control, prints accepted and rejected attempts
    %   and residual evaluations, plots both paths, and returns result.fixed
    %   and result.adaptive with each path, log and info. The scalar toy
    %   epsilon = 4z(1-z) (toys.foldToy from tests/support) is followed to
    %   epsilon = -1; this is not an ephemeris run. Counts include rejected
    %   attempts and landing evaluations, but exclude the initial residual
    %   evaluation.
    %   Figures follow plot_modes below; saved ones go to runs/ephemeris_halo/.
    %   Clears its local workspace and the command window, and closes figures.
    clear;
    clc;
    close('all');

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(root, 'toolbox'), fullfile(root, 'tests', 'support'));
    % Each figure is "off", "show" (on screen), "save" (to file, hidden) or "both".
    options.plot_modes = struct('fold', "show");
    options.output_folder = coa.figures.outputFolder("ephemeris_halo");
    coa.figures.checkModes(options.plot_modes, fieldnames(options.plot_modes));

    modes = {'fixed', 'adaptive'};
    results = cell(1, 2);
    for k = 1:2
        fprintf('Starting %s fold continuation...\n', modes{k});
        progress_fn = @(event) reportProgress(event, modes{k});
        [points, attempts, info] = ...
            coa.shooting.pseudoArclength(@toys.foldToy, 0, 0, ...
                                         'step_control', modes{k}, 'target', -1, ...
                                         'start_direction', 'increasing', ...
                                         'progress_fn', progress_fn);
        if ~info.converged
            error('pseudoArclengthDemo:NotConverged', ...
                  '%s fold continuation stopped: %s.', modes{k}, info.reason);
        end
        results{k} = struct('path', points, 'log', attempts, 'info', info);
        fprintf('%s: %d accepted, %d rejected, %d attempt evaluations\n', ...
                modes{k}, numel(points) - 1, sum(~attempts.accepted), ...
                sum(attempts.residual_evaluations));
    end

    result = struct('fixed', results{1}, 'adaptive', results{2});
    plotFold(result, options);
end

function reportProgress(event, mode)
    % Print rejected, landing and every 20th attempt.
    if ~event.accepted || event.landing || mod(event.attempt, 20) == 0
        fprintf('%s attempt %d: epsilon %.6f, step %.4g, accepted %d %s\n', ...
                mode, event.attempt, event.epsilon, event.step, ...
                event.accepted, event.reason);
        drawnow;
    end
end

function plotFold(result, options)
    % Both paths over the fold curve, and the step size per attempt.
    if string(options.plot_modes.fold) == "off"
        return
    end
    fig = coa.figures.create(options.plot_modes.fold, 'Name', ...
                             'Fixed and adaptive pseudo-arclength fold', 'Color', 'w');
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(layout);
    hold(ax, 'on');
    exact_z = linspace(0, result.fixed.path(end).unknowns, 300);
    plot(ax, exact_z, 4 * exact_z .* (1 - exact_z), 'k-', ...
         'DisplayName', 'Exact curve');
    plot(ax, [result.fixed.path.unknowns], [result.fixed.path.epsilon], 'b.', ...
         'DisplayName', 'Fixed');
    plot(ax, [result.adaptive.path.unknowns], [result.adaptive.path.epsilon], ...
         'ro', 'MarkerSize', 3, 'DisplayName', 'Adaptive');
    grid(ax, 'on');
    xlabel(ax, 'z');
    ylabel(ax, 'epsilon');
    title(ax, 'Fold traversal and target');
    legend(ax, 'Location', 'best');

    ax = nexttile(layout);
    hold(ax, 'on');
    plot(ax, result.fixed.log.attempt, result.fixed.log.step, 'b.-', ...
         'DisplayName', 'Fixed');
    attempts = result.adaptive.log;
    plot(ax, attempts.attempt, attempts.step, 'r.-', 'DisplayName', 'Adaptive');
    plot(ax, attempts.attempt(~attempts.accepted), ...
         attempts.step(~attempts.accepted), 'kx', ...
         'MarkerSize', 8, 'DisplayName', 'Rejected / refined');
    grid(ax, 'on');
    xlabel(ax, 'Attempt');
    ylabel(ax, 'Step');
    title(ax, 'Steps and rejected attempts');
    legend(ax, 'Location', 'best');

    ax = nexttile(layout);
    hold(ax, 'on');
    plot(ax, [result.fixed.path.epsilon], 'b.-', 'DisplayName', 'Fixed');
    plot(ax, [result.adaptive.path.epsilon], 'r.-', 'DisplayName', 'Adaptive');
    grid(ax, 'on');
    xlabel(ax, 'Accepted point');
    ylabel(ax, 'epsilon');
    title(ax, 'Continuation reverses through fold');
    legend(ax, 'Location', 'best');

    ax = nexttile(layout);
    hold(ax, 'on');
    plot(ax, cumsum(result.fixed.log.residual_evaluations), ...
         result.fixed.log.epsilon, 'b.-', 'DisplayName', 'Fixed');
    plot(ax, cumsum(result.adaptive.log.residual_evaluations), ...
         result.adaptive.log.epsilon, 'r.-', 'DisplayName', 'Adaptive');
    grid(ax, 'on');
    xlabel(ax, 'Cumulative attempt residual evaluations');
    ylabel(ax, 'Predictor epsilon');
    title(ax, 'Measured work including retries');
    legend(ax, 'Location', 'best');
    title(layout, 'Pseudo-arclength continuation: scalar fold');
    coa.figures.finish(fig, options, 'fold');
end
