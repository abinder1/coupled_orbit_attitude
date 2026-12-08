% Copyright (c) 2026 Andrew Binder

function plotContinuationStep(patches, reference, epsilon, attempt, options, parameters)
    % PLOTCONTINUATIONSTEP Save an accepted trajectory and continuity snapshot.
    %   The reference is shown at epsilon zero; later frames are state-only
    %   propagations of each accepted shooting segment at its own epsilon.
    %   Per-segment defects are diagnostics, not epsilon-one validation.
    folder = fullfile(options.output_folder, 'continuation-frames');
    if ~isfolder(folder)
        [created, message] = mkdir(folder);
        if ~created
            error('ephemerisHaloSupport:plotContinuationStep:OutputFailed', ...
                  '%s', message);
        end
    end
    filename = sprintf('attempt-%04d', attempt);
    first = options.padding_before * options.per_revolution + 1;
    last = first + options.retained_revolutions * options.per_revolution;
    count = numel(patches.durations);
    errors = zeros(1, count);
    position_m = zeros(1, count);
    fig = figure('Color', 'w', 'Position', [100, 100, 1450, 900], 'Visible', 'off');
    cleanup = onCleanup(@() close(fig));
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    axes_list = gobjects(1, 4);
    for k = 1:4
        axes_list(k) = nexttile(layout);
        hold(axes_list(k), 'on');
        grid(axes_list(k), 'on');
        box(axes_list(k), 'on');
    end
    retained_color = [0.05, 0.35, 0.72];
    padding_color = [0.86, 0.42, 0.08];
    reference_color = [0.45, 0.45, 0.45];
    for k = 1:options.per_revolution
        span = reference.epochs(k) + [0, reference.durations(k)];
        solution = ephemerisHaloSupport.propagate(span, reference.states(:, k), 0, ...
                                                  parameters, options.validation_ode);
        times = linspace(span(1), span(2), options.samples_per_segment);
        state = deval(solution, times);
        plot3(axes_list(1), state(1, :), state(2, :), state(3, :), '--', ...
              'Color', reference_color);
        plot(axes_list(2), state(1, :), state(2, :), '--', 'Color', reference_color);
    end
    for k = 1:count
        span = patches.epochs(k) + [0, patches.durations(k)];
        solution = ephemerisHaloSupport.propagate(span, patches.states(:, k), ...
                                                  epsilon, parameters, ...
                                                  options.validation_ode);
        times = linspace(span(1), span(2), options.samples_per_segment);
        state = deval(solution, times);
        defect = state(:, end) - patches.states(:, k + 1);
        errors(k) = norm(defect, Inf);
        moon = parameters.ephemeris.moon(span(2));
        propagated = emframe.orbit.pulsatingToEmbInertial(state(:, end), moon);
        target = emframe.orbit.pulsatingToEmbInertial(patches.states(:, k + 1), moon);
        position_m(k) = norm(propagated(1:3) - target(1:3)) * ...
                        options.length_scale * 1000;
        color = padding_color;
        style = '--';
        if k >= first && k < last
            color = retained_color;
            style = '-';
        end
        plot3(axes_list(1), state(1, :), state(2, :), state(3, :), style, ...
              'Color', color, 'LineWidth', 1.2);
        plot(axes_list(2), state(1, :), state(2, :), style, ...
             'Color', color, 'LineWidth', 1.2);
        days = (times - reference.epochs(first)) * options.time_scale / 86400;
        plot(axes_list(3), days, state(3, :), style, 'Color', color, 'LineWidth', 1.2);
    end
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
    xlabel(axes_list(4), 'Segment');
    ylabel(axes_list(4), 'Position defect (m)');
    title(axes_list(4), 'Patch position defects (display floor 10^{-9} m)');
    legend(axes_list(1), ...
           [plot3(axes_list(1), NaN, NaN, NaN, '--', 'Color', reference_color), ...
            plot3(axes_list(1), NaN, NaN, NaN, '-', 'Color', retained_color), ...
            plot3(axes_list(1), NaN, NaN, NaN, '--', 'Color', padding_color)], ...
           {'CR3BP reference', 'Retained', 'Padding'}, 'Location', 'best');
    if attempt == 0
        label = 'Reference before initial correction';
    else
        label = sprintf('Accepted attempt %d', attempt);
    end
    title(layout, sprintf(['%s, \\epsilon = %.6f; ', ...
                           'max patch position defect %.3g m'], ...
                          label, epsilon, max(position_m)));
    save(fullfile(folder, [filename, '.mat']), 'patches', 'epsilon', 'attempt', ...
         'errors', 'position_m');
    exportgraphics(fig, fullfile(folder, [filename, '.png']), 'Resolution', 200);
    clear cleanup;
end
