% Copyright (c) 2026 Andrew Binder

function plotCost(config, runs)
    % PLOTCOST Solver cost of the two tethers for every Ldot.
    %   tetherDynamicsSupport.plots.plotCost(config, runs)
    %   config comes from demoConfig and runs from runCases.
    %   config.plot_modes.cost says whether it is drawn, shown and saved
    %   (coa.figures.finish).
    if string(config.plot_modes.cost) == "off"
        return
    end
    rates = config.length_rate_values_mps;
    metrics = {'steps', 'function_evaluations', 'wall_time'};
    labels = {'ode113 steps', 'function evaluations', 'wall time [s]'};

    fig = coa.figures.create(config.plot_modes.cost, 'Name', 'Solver cost');
    layout = tiledlayout(1, numel(metrics), 'TileSpacing', 'compact');
    title(layout, 'Solver cost (no spring/damper vs critically damped)');

    % Grouped bars: one pair per Ldot.
    for m = 1:numel(metrics)
        nexttile;
        values = [cellfun(@(result) result.(metrics{m}), runs.uncorrected), ...
                  cellfun(@(result) result.(metrics{m}), runs.critical)];
        bar(rates, values);
        xlabel('Ldot [m/s]');
        ylabel(labels{m});
        if m == 1
            legend('no spring/damper', 'critically damped', 'Location', 'best');
        end
    end
    coa.figures.finish(fig, config, 'cost');
end
