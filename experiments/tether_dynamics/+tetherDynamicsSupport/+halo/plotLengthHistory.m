% Copyright (c) 2026 Andrew Binder

function fig = plotLengthHistory(cases, ode_opts)
    % PLOTLENGTHHISTORY Tether length and constraint residual versus time.
    %   fig = tetherDynamicsSupport.halo.plotLengthHistory(cases, ode_opts)
    %   draws each case's length over its prescribed L0 + Ldot * t (top)
    %   and the residual [m] on a log axis (bottom), labeled with the
    %   solver tolerances in ode_opts.
    fig = figure('Units', 'inches', 'Position', [1, 1, 6.5, 5.2], 'Color', 'w');
    tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    % Top: wide gray prescribed lengths under the propagated lengths.
    ax1 = nexttile(tl);
    hold(ax1, 'on');
    handles = gobjects(1, numel(cases) + 1);
    for k = 1:numel(cases)
        h_ref = plot(ax1, cases(k).t_days, cases(k).prescribed, '-', ...
                     'Color', [0.8, 0.8, 0.8], 'LineWidth', 4);
        if k == 1
            handles(end) = h_ref;
        end
    end
    for k = 1:numel(cases)
        handles(k) = plot(ax1, cases(k).t_days, cases(k).length, '-', ...
                          'Color', cases(k).color, 'LineWidth', 1.8);
    end
    styleAxes(ax1);
    ylabel(ax1, 'Tether length [km]', 'Interpreter', 'latex');
    title(ax1, 'Tether Length Follows the Prescribed Schedule', ...
          'Interpreter', 'latex');
    legend(ax1, handles, [cases.label, "Prescribed $L_0 + \dot{L}\,t$"], ...
           'Interpreter', 'latex', 'Location', 'southwest', 'Box', 'off', ...
           'FontSize', 7);
    ax1.XTickLabel = [];

    % Bottom: length error on a log axis, with the solver tolerances.
    ax2 = nexttile(tl);
    hold(ax2, 'on');
    for k = 1:numel(cases)
        % Skip t = 0, where the residual is exactly zero
        semilogy(ax2, cases(k).t_days(2:end), cases(k).residual_m(2:end), '-', ...
                 'Color', cases(k).color, 'LineWidth', 1.4);
    end
    ax2.YScale = 'log';
    styleAxes(ax2);
    xlabel(ax2, 'Elapsed time [days]', 'Interpreter', 'latex');
    ylabel(ax2, 'Constraint residual [m]', 'Interpreter', 'latex');
    title(ax2, ['Constraint Residual ', ...
                '$\left| \, \|\mathbf{d}\|^2 - (L_0 + \dot{L}t)^2 \right|$'], ...
          'Interpreter', 'latex');

    tol_str = sprintf(['\\textbf{Numerical tolerances}\n', ...
                       'Absolute: $%s$\nRelative: $%s$'], ...
                      latexSci(ode_opts.AbsTol), latexSci(ode_opts.RelTol));
    text(ax2, 0.98, 0.06, tol_str, 'Units', 'normalized', ...
         'Interpreter', 'latex', 'FontSize', 9, ...
         'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
         'BackgroundColor', [0.97, 0.97, 0.97], 'EdgeColor', [0.6, 0.6, 0.6], ...
         'LineWidth', 0.75, 'Margin', 5);
end

function s = latexSci(v)
    % Format a scalar as a LaTeX power of ten, e.g. 1e-10 -> 10^{-10} and
    % 2.5e-10 -> 2.5\times10^{-10}.
    e = floor(log10(v));
    m = v / 10^e;
    if abs(m - 1) < 1e-9
        s = sprintf('10^{%d}', e);
    else
        s = sprintf('%.3g\\times10^{%d}', m, e);
    end
end
