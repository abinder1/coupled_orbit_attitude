% Copyright (c) 2026 Andrew Binder

function plotContinuationStep(patches, reference, epsilon, attempt, options, parameters)
    % PLOTCONTINUATIONSTEP Save an accepted trajectory and continuity snapshot.
    %   ephemerisHaloSupport.plots.plotContinuationStep(patches, ...
    %       reference, epsilon, attempt, options, parameters)
    %   The reference is shown at epsilon zero; later frames are state-only
    %   propagations of each accepted shooting segment at its own epsilon.
    %   Per-segment defects are diagnostics, not epsilon-one validation.
    folder = fullfile(options.output_folder, 'continuation-frames');
    if ~isfolder(folder)
        [created, message] = mkdir(folder);
        if ~created
            error('ephemerisHaloSupport:plots:plotContinuationStep:OutputFailed', ...
                  '%s', message);
        end
    end
    filename = sprintf('attempt-%04d', attempt);
    fig = figure('Color', 'w', 'Position', [100, 100, 1450, 900], 'Visible', 'off');
    cleanup = onCleanup(@() close(fig));
    [layout, axes_list] = newFrameAxes(fig);
    plotReferenceArc(axes_list, reference, parameters, options);
    defects = propagatePatches(axes_list, patches, reference, epsilon, parameters, ...
                               options);
    finishFrame(axes_list, layout, defects.position_m, attempt, epsilon);
    % save writes these variable names into the frame file.
    errors = defects.errors;
    position_m = defects.position_m;
    save(fullfile(folder, [filename, '.mat']), 'patches', 'epsilon', 'attempt', ...
         'errors', 'position_m');
    coa.figures.style(fig);
    exportgraphics(fig, fullfile(folder, [filename, '.png']), 'Resolution', 200);
    clear cleanup;
end

function [layout, axes_list] = newFrameAxes(fig)
    % NEWFRAMEAXES A 2 x 2 tiled layout of held, gridded, boxed axes.
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    axes_list = gobjects(1, 4);
    for k = 1:4
        axes_list(k) = nexttile(layout);
        hold(axes_list(k), 'on');
        grid(axes_list(k), 'on');
        box(axes_list(k), 'on');
    end
end

function plotReferenceArc(axes_list, reference, parameters, options)
    % PLOTREFERENCEARC Dashed epsilon-zero reference over its first revolution.
    % Drawn in the 3-D (axes 1) and in-plane (axes 2) panels.
    colors = frameColors();
    for k = 1:options.per_revolution
        span = reference.epochs(k) + [0, reference.durations(k)];
        solution = ephemerisHaloSupport.propagate(span, reference.states(:, k), 0, ...
                                                  parameters, options.validation_ode);
        times = linspace(span(1), span(2), options.samples_per_segment);
        state = deval(solution, times);
        plot3(axes_list(1), state(1, :), state(2, :), state(3, :), '--', ...
              'Color', colors.reference);
        plot(axes_list(2), state(1, :), state(2, :), '--', 'Color', colors.reference);
    end
end

function defects = propagatePatches(axes_list, patches, reference, epsilon, ...
                                    parameters, options)
    % PROPAGATEPATCHES Propagate and draw each segment at epsilon; measure its defect.
    % Retained segments are solid blue, padding dashed orange, in the 3-D,
    % in-plane and z-versus-days panels. defects holds per-segment errors
    % (state infinity norm, solver units) and position_m (EMB inertial, m).
    colors = frameColors();
    [first, last] = ephemerisHaloSupport.retainedArc(options);
    count = numel(patches.durations);
    errors = zeros(1, count);
    position_m = zeros(1, count);
    for k = 1:count
        span = patches.epochs(k) + [0, patches.durations(k)];
        solution = ephemerisHaloSupport.propagate(span, patches.states(:, k), ...
                                                  epsilon, parameters, ...
                                                  options.validation_ode);
        times = linspace(span(1), span(2), options.samples_per_segment);
        state = deval(solution, times);

        % Defect against the next patch, in solver units and inertial meters.
        [defect, position_m(k)] = ...
            ephemerisHaloSupport.segmentDefect(state(:, end), ...
                                               patches.states(:, k + 1), span(2), ...
                                               parameters, options.length_scale);
        errors(k) = norm(defect, Inf);

        % Retained segments solid, padding dashed.
        color = colors.padding;
        style = '--';
        if k >= first && k < last
            color = colors.retained;
            style = '-';
        end
        plot3(axes_list(1), state(1, :), state(2, :), state(3, :), style, ...
              'Color', color, 'LineWidth', 1.2);
        plot(axes_list(2), state(1, :), state(2, :), style, ...
             'Color', color, 'LineWidth', 1.2);
        days_from_perigee = (times - reference.epochs(first)) * ...
                            options.time_scale / coa.util.secondsPerDay();
        plot(axes_list(3), days_from_perigee, state(3, :), style, ...
             'Color', color, 'LineWidth', 1.2);
    end
    defects = struct('errors', errors, 'position_m', position_m);
end

function finishFrame(axes_list, layout, position_m, attempt, epsilon)
    % FINISHFRAME Label the geometry panels; draw the defect panel, legend, title.
    colors = frameColors();
    count = numel(position_m);

    % Label the three geometry panels, then draw the defect panel.
    xlabel(axes_list(1), 'x / d_{EM}');
    ylabel(axes_list(1), 'y / d_{EM}');
    zlabel(axes_list(1), 'z / d_{EM}');
    title(axes_list(1), '3-D pulsating geometry');
    view(axes_list(1), 35, 23);
    axis(axes_list(1), 'equal');
    xlabel(axes_list(2), 'x / Earth-Moon distance');
    ylabel(axes_list(2), 'y / Earth-Moon distance');
    title(axes_list(2), 'In-plane geometry');
    axis(axes_list(2), 'equal');
    xlabel(axes_list(3), 'Days from reference perigee');
    ylabel(axes_list(3), 'z / Earth-Moon distance');
    title(axes_list(3), 'Out-of-plane evolution');
    semilogy(axes_list(4), 1:count, max(position_m, 1e-9), 'o-');
    % hold on keeps the axes linear, even for semilogy.
    set(axes_list(4), 'YScale', 'log');
    xlabel(axes_list(4), 'Segment');
    ylabel(axes_list(4), 'Position defect (m)');
    title(axes_list(4), 'Patch position defects (display floor 10^{-9} m)');

    % Invisible NaN lines stand in for each line style in the legend.
    legend(axes_list(1), ...
           [plot3(axes_list(1), NaN, NaN, NaN, '--', 'Color', colors.reference), ...
            plot3(axes_list(1), NaN, NaN, NaN, '-', 'Color', colors.retained), ...
            plot3(axes_list(1), NaN, NaN, NaN, '--', 'Color', colors.padding)], ...
           {'CR3BP reference', 'Retained', 'Padding'}, 'Location', 'best');
    if attempt == 0
        label = 'Reference before initial correction';
    else
        label = sprintf('Accepted attempt %d', attempt);
    end
    title(layout, sprintf(['%s, \\epsilon = %.6f; ', ...
                           'max patch position defect %.3g m'], ...
                          label, epsilon, max(position_m)));
end

function colors = frameColors()
    % FRAMECOLORS RGB rows for retained and padding segments and the reference.
    % The coa.figures.palette blue and orange series, and its context gray.
    palette = coa.figures.palette();
    colors = struct('retained', palette.series(1, :), ...
                    'padding', palette.series(2, :), ...
                    'reference', palette.context);
end
