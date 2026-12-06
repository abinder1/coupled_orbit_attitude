% Copyright (c) 2026 Andrew Binder

function plotErrorMagnitude(ax, time, error, sigma, config, color)
    % PLOTERRORMAGNITUDE Draw the magnitude and shade the visible region below 3 sigma.
    hold(ax, 'on');

    bound = 3 * sigma;
    boundary_color = [0.45, 0.45, 0.45];
    plot(ax, time, bound, '-', 'Color', boundary_color, 'LineWidth', 0.5, ...
         'HandleVisibility', 'off');

    update_times = config.measurement_times * config.time_scale / 60;
    xline(ax, update_times, ':', 'Color', [0.65, 0.65, 0.65], ...
          'HandleVisibility', 'off');

    plot(ax, time, abs(error), 'Color', color, 'LineWidth', 1.1);
    set(ax, 'YScale', 'log', 'XScale', 'linear');
    limits = ylim(ax);
    % Zero cannot be displayed on a log axis; shade down to its lower limit.
    lower = limits(1);
    shade = fill(ax, [time, fliplr(time)], ...
                 [max(bound, lower), lower * ones(size(time))], ...
                 color, 'FaceAlpha', 0.12, 'EdgeColor', 'none', ...
                 'HandleVisibility', 'off');
    ylim(ax, limits);
    uistack(shade, 'bottom');
    grid(ax, 'on');
end
