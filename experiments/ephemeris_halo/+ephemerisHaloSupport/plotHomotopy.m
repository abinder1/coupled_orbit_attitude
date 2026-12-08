% Copyright (c) 2026 Andrew Binder

function plotHomotopy(result, reference, validation, options, parameters)
    % PLOTHOMOTOPY Plot continuation, retained geometry and validation.
    %   ephemerisHaloSupport.plotHomotopy(result, reference, validation,
    %   options, parameters) follows options.plot_modes: 'save', 'show' or 'off'.
    variables = coa.shooting.packVariables(reference);
    unknowns = [result.path.unknowns];
    displacement = unknowns(1:numel(variables), :) - variables;
    costs = sum(displacement .* (result.options.weights * displacement), 1) / 2;
    state_count = numel(reference.states);
    state_delta = reshape(displacement(1:state_count, :), 6, [], numel(result.path));
    position_delta = reshape(vecnorm(state_delta(1:3, :, :), 2, 1), ...
                             [], numel(result.path));
    max_position = max(position_delta, [], 1);
    if ~strcmp(options.plot_modes.path, 'off')
        fig = figure('Name', 'Homotopy path', 'Color', 'w', 'Visible', ...
                     visibility(options.plot_modes.path));
        layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
        ax = nexttile(layout);
        plot(ax, [result.path.epsilon], costs, '.-');
        grid(ax, 'on');
        xlabel(ax, 'epsilon');
        ylabel(ax, 'Weighted cost');
        title(ax, 'Least-change cost');
        ax = nexttile(layout);
        plot(ax, [result.path.epsilon], max_position, '.-');
        grid(ax, 'on');
        xlabel(ax, 'epsilon');
        ylabel(ax, 'Pulsating position displacement');
        title(ax, 'Maximum patch displacement');
        ax = nexttile(layout);
        plot(ax, result.log.attempt, result.log.step, '.-');
        hold(ax, 'on');
        rejected = ~result.log.accepted;
        plot(ax, result.log.attempt(rejected), result.log.step(rejected), 'rx');
        grid(ax, 'on');
        xlabel(ax, 'Attempt');
        ylabel(ax, 'Arclength step');
        title(ax, 'Steps and rejected attempts');
        ax = nexttile(layout);
        plot(ax, result.log.attempt, result.log.epsilon, '.-');
        grid(ax, 'on');
        xlabel(ax, 'Attempt');
        ylabel(ax, 'Predictor epsilon');
        title(ax, 'Continuation progress');
        finishPlot(fig, options.plot_modes.path, options.output_folder, 'path.png');
    end
    if ~strcmp(options.plot_modes.geometry, 'off')
        fig = figure('Name', 'Retained halo geometry', 'Color', 'w', 'Visible', ...
                     visibility(options.plot_modes.geometry));
        ax = axes(fig);
        first = validation.retained_first;
        last = validation.retained_last;
        times = validation.times;
        retained = times >= result.patches.epochs(first) & ...
                   times <= result.patches.epochs(last);
        trajectory = validation.pulsating(:, retained);
        reference_arc = [];
        for k = first:last - 1
            span = reference.epochs(k) + [0, reference.durations(k)];
            solution = ephemerisHaloSupport.propagate(span, reference.states(:, k), ...
                                                      0, parameters, ...
                                                      options.validation_ode);
            sample_times = linspace(span(1), span(2), options.samples_per_segment + 1);
            reference_arc = [reference_arc, deval(solution, sample_times)];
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
        xlabel(ax, 'x');
        ylabel(ax, 'y');
        zlabel(ax, 'z');
        title(ax, 'Retained two-revolution arc');
        legend(ax, 'Location', 'best');
        finishPlot(fig, options.plot_modes.geometry, options.output_folder, ...
                   'geometry.png');
    end
    if ~strcmp(options.plot_modes.validation, 'off')
        fig = figure('Name', 'Independent validation', 'Color', 'w', 'Visible', ...
                     visibility(options.plot_modes.validation));
        layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
        ax = nexttile(layout);
        semilogy(ax, max(validation.segment_error, realmin), '.-');
        hold(ax, 'on');
        yline(ax, options.validation_tolerance, 'r--', 'Gate');
        grid(ax, 'on');
        xlabel(ax, 'Segment');
        ylabel(ax, 'Infinity-norm state defect');
        title(ax, 'Independent segment continuity');
        ax = nexttile(layout);
        difference = validation.inertial_arc - validation.ballistic_inertial;
        plot(ax, validation.retained_times, vecnorm(difference(1:3, :), 2, 1) * ...
             options.length_scale, 'b-');
        grid(ax, 'on');
        xlabel(ax, 'Solver time');
        ylabel(ax, 'Position difference (km)');
        title(ax, 'Independent inertial frame cross-check');
        first = validation.retained_first;
        last = validation.retained_last;
        retained = validation.times >= result.patches.epochs(first) & ...
                   validation.times <= result.patches.epochs(last);
        difference = validation.ballistic_inertial - ...
                     validation.emb_inertial(:, retained);
        days = (validation.retained_times - result.patches.epochs(first)) * ...
               options.time_scale / 86400;
        ax = nexttile(layout);
        plot(ax, days, vecnorm(difference(1:3, :), 2, 1) * options.length_scale);
        grid(ax, 'on');
        xlabel(ax, 'Days from retained start');
        ylabel(ax, 'Position difference (km)');
        title(ax, 'Ballistic versus shooting');
        ax = nexttile(layout);
        plot(ax, days, vecnorm(difference(4:6, :), 2, 1) * ...
             options.length_scale / options.time_scale * 1000);
        grid(ax, 'on');
        xlabel(ax, 'Days from retained start');
        ylabel(ax, 'Velocity difference (m/s)');
        title(ax, 'Ballistic versus shooting');
        finishPlot(fig, options.plot_modes.validation, options.output_folder, ...
                   'validation.png');
    end
end

function visible = visibility(mode)
    if strcmp(mode, 'show')
        visible = 'on';
    elseif strcmp(mode, 'save')
        visible = 'off';
    else
        error('ephemerisHaloSupport:plotHomotopy:InvalidMode', ...
              'Plot mode must be show, save or off.');
    end
end

function finishPlot(fig, mode, folder, name)
    if strcmp(mode, 'save')
        exportgraphics(fig, fullfile(folder, name), 'Resolution', 150);
        close(fig);
    end
end
