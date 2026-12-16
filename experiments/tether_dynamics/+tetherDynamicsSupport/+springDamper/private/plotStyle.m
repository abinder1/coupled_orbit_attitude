% Copyright (c) 2026 Andrew Binder

function style = plotStyle()
    % PLOTSTYLE Shared line styles for the spring-damper plots.
    %   style = plotStyle() gives gray dashed for uncorrected, blue for
    %   critically damped and black dots for theory.
    style.uncorrected = {'Color', [0.35, 0.35, 0.35], 'LineStyle', '--', ...
                         'LineWidth', 1.4};
    style.critical = {'Color', [0, 0.447, 0.741], 'LineWidth', 1.6};
    style.theory = {'k.', 'MarkerSize', 6};
end
