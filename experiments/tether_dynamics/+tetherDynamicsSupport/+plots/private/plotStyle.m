% Copyright (c) 2026 Andrew Binder

function style = plotStyle()
    % PLOTSTYLE Shared line styles for the spring-damper plots.
    %   style = plotStyle() gives gray dashed for uncorrected, blue for
    %   critically damped and black dots for theory, as plot name-value
    %   lists, and the critically damped blue alone as critical_color. The
    %   blue is coa.figures.palette's first series color.
    style.critical_color = coa.figures.palette().series(1, :);
    style.uncorrected = {'Color', [0.35, 0.35, 0.35], 'LineStyle', '--', ...
                         'LineWidth', 1.4};
    style.critical = {'Color', style.critical_color, 'LineWidth', 1.6};
    style.theory = {'k.', 'MarkerSize', 6};
end
