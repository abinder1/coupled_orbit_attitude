% Copyright (c) 2026 Andrew Binder

function plotHomotopy(result, reference, validation, options, parameters)
    % PLOTHOMOTOPY Plot continuation, retained geometry and validation.
    %   ephemerisHaloSupport.output.plotHomotopy(result, reference, validation,
    %   options, parameters) follows options.plot_modes (coa.figures.checkModes).
    if ~strcmp(options.plot_modes.path, 'off')
        plotPath(result, reference, validation, options);
    end
    if ~strcmp(options.plot_modes.geometry, 'off')
        plotRetainedGeometry(result, reference, validation, options, parameters);
    end
    if ~strcmp(options.plot_modes.validation, 'off')
        plotValidation(result, validation, options);
        plotPatchDefects(result, validation, options);
    end
end

function plotPath(result, reference, validation, options)
    % PLOTPATH Continuation path: cost, displacement, steps and epsilon.
    % Displacement is the largest patch position change from the reference,
    % in pulsating units, at each accepted path point.
    variables = coa.shooting.packVariables(reference);
    unknowns = [result.path.unknowns];
    displacement = unknowns(1:numel(variables), :) - variables;
    costs = validation.cost.path;
    state_count = numel(reference.states);
    state_delta = reshape(displacement(1:state_count, :), 6, [], numel(result.path));
    position_delta = reshape(vecnorm(state_delta(1:3, :, :), 2, 1), ...
                             [], numel(result.path));
    max_position = max(position_delta, [], 1);

    path_style = 'o-';
    if numel(result.path) <= 2
        path_style = 'o';
    end
    fig = coa.figures.create(options.plot_modes.path, 'Name', 'Homotopy path', ...
                             'Color', 'w', 'Position', [100, 100, 1200, 850]);
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');

    % (a) Accepted weighted cost.
    ax = nexttile(layout);
    plot(ax, [result.path.epsilon], costs, path_style, 'MarkerSize', 5);
    hold(ax, 'on');
    if options.enforce_cost_limit
        cost_label = 'Cost limit';
    else
        cost_label = 'Cost benchmark';
    end
    yline(ax, validation.cost.limit, 'r--', cost_label);
    grid(ax, 'on');
    xlabel(ax, 'Homotopy parameter \epsilon');
    ylabel(ax, 'Weighted least-change cost J');
    title(ax, '(a) Accepted weighted cost');

    % (b) Displacement from the reference.
    ax = nexttile(layout);
    plot(ax, [result.path.epsilon], max_position, path_style, 'MarkerSize', 5);
    grid(ax, 'on');
    xlabel(ax, 'Homotopy parameter \epsilon');
    ylabel(ax, 'Maximum position change (pulsating units)');
    title(ax, '(b) Displacement from the reference');

    % (c) Steps (red crosses: rejected).
    ax = nexttile(layout);
    plot(ax, result.log.attempt, result.log.step, 'o-', 'MarkerSize', 5);
    hold(ax, 'on');
    rejected = ~result.log.accepted;
    plot(ax, result.log.attempt(rejected), result.log.step(rejected), 'rx');
    grid(ax, 'on');
    xlabel(ax, 'Continuation attempt');
    ylabel(ax, 'Pseudo-arclength step');
    title(ax, '(c) Steps (red crosses: rejected)');
    integerAttemptTicks(ax, result.log.attempt);

    % (d) Accepted path (crosses: rejected predictions).
    ax = nexttile(layout);
    accepted = result.log.accepted;
    plot(ax, result.log.attempt(accepted), [result.path(2:end).epsilon], ...
         'o-', 'MarkerSize', 5);
    hold(ax, 'on');
    plot(ax, result.log.attempt(~accepted), result.log.epsilon(~accepted), 'rx');
    grid(ax, 'on');
    xlabel(ax, 'Continuation attempt');
    ylabel(ax, 'Homotopy parameter \epsilon');
    title(ax, '(d) Accepted path (crosses: rejected predictions)');
    integerAttemptTicks(ax, result.log.attempt);
    finishPlot(fig, options.plot_modes.path, options.output_folder, 'path');
end

function plotRetainedGeometry(result, reference, validation, options, parameters)
    % PLOTRETAINEDGEOMETRY Retained arc: reference, shooting, ballistic and patches.
    % The CR3BP reference is repropagated at epsilon zero over the retained
    % segments.
    fig = coa.figures.create(options.plot_modes.geometry, ...
                             'Name', 'Retained halo geometry', ...
                             'Color', 'w', 'Position', [100, 100, 1200, 850]);
    ax = axes(fig);
    first = validation.retained_first;
    last = validation.retained_last;
    times = validation.times;
    retained = times >= result.patches.epochs(first) & ...
               times <= result.patches.epochs(last);
    trajectory = validation.pulsating(:, retained);
    reference_arc = zeros(6, (last - first) * (options.samples_per_segment + 1));
    for k = first:last - 1
        span = reference.epochs(k) + [0, reference.durations(k)];
        solution = ephemerisHaloSupport.propagate(span, reference.states(:, k), ...
                                                  0, parameters, ...
                                                  options.validation_ode);
        sample_times = linspace(span(1), span(2), options.samples_per_segment + 1);
        columns = (k - first) * (options.samples_per_segment + 1) + ...
                  (1:options.samples_per_segment + 1);
        reference_arc(:, columns) = deval(solution, sample_times);
    end
    plot3(ax, reference_arc(1, :), reference_arc(2, :), reference_arc(3, :), ...
          'k-', 'DisplayName', 'CR3BP reference');
    hold(ax, 'on');
    plot3(ax, trajectory(1, :), trajectory(2, :), trajectory(3, :), 'b-', ...
          'DisplayName', 'Ephemeris shooting arcs');
    plot3(ax, validation.ballistic_pulsating(1, :), ...
          validation.ballistic_pulsating(2, :), ...
          validation.ballistic_pulsating(3, :), 'r--', ...
          'DisplayName', 'Ballistic propagation');
    scatter3(ax, result.patches.states(1, first:last), ...
             result.patches.states(2, first:last), ...
             result.patches.states(3, first:last), 20, 'b', 'filled', ...
             'DisplayName', 'Corrected patches');
    axis(ax, 'equal');
    grid(ax, 'on');
    view(ax, 3);
    xlabel(ax, 'x (pulsating units)');
    ylabel(ax, 'y (pulsating units)');
    zlabel(ax, 'z (pulsating units)');
    title(ax, sprintf('Retained %d-revolution halo arc', ...
                      options.retained_revolutions));
    legend(ax, 'Location', 'southoutside', 'Orientation', 'horizontal');
    finishPlot(fig, options.plot_modes.geometry, options.output_folder, ...
               'geometry');
end

function plotValidation(result, validation, options)
    % PLOTVALIDATION Independent validation: continuity, frame and ballistic checks.
    fig = coa.figures.create(options.plot_modes.validation, ...
                             'Name', 'Independent validation', ...
                             'Color', 'w', 'Position', [100, 100, 1200, 850]);
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');

    % (a) Independent segment continuity.
    ax = nexttile(layout);
    semilogy(ax, max(validation.segment_error, realmin), '.-');
    hold(ax, 'on');
    yline(ax, options.validation_tolerance, 'r--', 'Gate');
    grid(ax, 'on');
    xlabel(ax, 'Segment');
    ylabel(ax, 'State defect (solver infinity norm)');
    title(ax, '(a) Independent segment continuity');

    % (b) Inertial-frame cross-check.
    ax = nexttile(layout);
    difference = validation.inertial_arc - validation.ballistic_inertial;
    days = (validation.retained_times - ...
            result.patches.epochs(validation.retained_first)) * ...
           options.time_scale / coa.util.secondsPerDay();
    plot(ax, days, vecnorm(difference(1:3, :), 2, 1) * ...
         options.length_scale * coa.util.metersPerKilometer(), 'b-');
    grid(ax, 'on');
    xlabel(ax, 'Days from retained start');
    ylabel(ax, 'Position difference (m)');
    title(ax, '(b) Inertial-frame cross-check');
    first = validation.retained_first;
    last = validation.retained_last;
    retained = validation.times >= result.patches.epochs(first) & ...
               validation.times <= result.patches.epochs(last);
    difference = validation.ballistic_inertial - ...
                 validation.emb_inertial(:, retained);

    % (c) Ballistic versus shooting: position.
    ax = nexttile(layout);
    plot(ax, days, vecnorm(difference(1:3, :), 2, 1) * options.length_scale);
    grid(ax, 'on');
    xlabel(ax, 'Days from retained start');
    ylabel(ax, 'Position difference (km)');
    title(ax, '(c) Ballistic versus shooting: position');

    % (d) Ballistic versus shooting: velocity.
    ax = nexttile(layout);
    plot(ax, days, vecnorm(difference(4:6, :), 2, 1) * ...
         options.length_scale / options.time_scale * coa.util.metersPerKilometer());
    grid(ax, 'on');
    xlabel(ax, 'Days from retained start');
    ylabel(ax, 'Velocity difference (m/s)');
    title(ax, '(d) Ballistic versus shooting: velocity');
    finishPlot(fig, options.plot_modes.validation, options.output_folder, ...
               'validation');
end

function plotPatchDefects(result, validation, options)
    % PLOTPATCHDEFECTS Per-patch state and position continuity defects.
    fig = coa.figures.create(options.plot_modes.validation, ...
                             'Name', 'Per-patch continuity', ...
                             'Color', 'w', 'Position', [100, 100, 1100, 750]);
    layout = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');

    % (a) Independently propagated state continuity.
    ax = nexttile(layout);
    semilogy(ax, 2:numel(result.patches.epochs), ...
             max(validation.segment_error, realmin), 'o-');
    hold(ax, 'on');
    yline(ax, options.validation_tolerance, 'r--', 'State gate');
    grid(ax, 'on');
    xlabel(ax, 'End patch index');
    ylabel(ax, 'State defect (solver infinity norm)');
    title(ax, '(a) Independently propagated state continuity');

    % (b) Independently propagated position continuity.
    ax = nexttile(layout);
    semilogy(ax, 2:numel(result.patches.epochs), ...
             max(validation.segment_position_m, realmin), 'o-');
    grid(ax, 'on');
    xlabel(ax, 'End patch index');
    ylabel(ax, 'EMB-inertial position defect (m)');
    title(ax, '(b) Independently propagated position continuity');
    finishPlot(fig, options.plot_modes.validation, options.output_folder, ...
               'patch-defects');
end

function integerAttemptTicks(ax, attempts)
    % Label every attempt only when there are few enough to stay legible.
    if numel(attempts) <= 10
        xticks(ax, attempts);
    end
end

function finishPlot(fig, mode, folder, stem)
    % Apply the shared styling, then let coa.figures.finish follow mode: in
    % "save" and "both" modes it writes stem.png (300 dpi) and a vector
    % stem.pdf to folder, and "save" closes the hidden figure.
    set(findall(fig, 'Type', 'axes'), 'FontName', 'Arial', 'FontSize', 11, ...
        'LineWidth', 0.9, 'Box', 'on');
    set(findall(fig, 'Type', 'line'), 'LineWidth', 1.4);
    files = fullfile(folder, stem + [".png", ".pdf"]);
    coa.figures.finish(fig, mode, files, "resolution", 300);
end
