% Copyright (c) 2026 Andrew Binder

function result = haloCorrectionDemo()
    % HALOCORRECTIONDEMO Run and visualize the CR3BP halo correction.
    %   result = haloCorrectionDemo() corrects the configured halo seed,
    %   plots the Newton residual history and the full-period orbit, and
    %   returns the corrected state, period, correction info, and closure error.
    experiment_folder = fileparts(mfilename('fullpath'));
    root_folder = fullfile(experiment_folder, '..', '..');
    addpath(fullfile(root_folder, 'toolbox'));

    config = coa.sim.ScenarioConfig();
    mu = 0.012150585609624;
    period_guess = 2.78261469;
    [state_0, period, info] = ...
        coa.orbit.correctHalo(config.halo_state, period_guess, mu);

    solver_options = odeset('AbsTol', 1e-13, 'RelTol', 1e-13);
    rhs = @(time, state) [state(4:6); coa.orbit.cr3bp(state, mu)];
    solution = ode113(rhs, [0, period], state_0, solver_options);
    sample_times = linspace(0, period, 1000);
    orbit = deval(solution, sample_times);
    return_error = norm(orbit(:, end) - state_0, Inf);

    fprintf('Corrected halo period: %.12f\n', period);
    fprintf('Newton iterations: %d\n', info.iterations);
    fprintf('Final symmetry residual: %.3e\n', info.final_residual);
    fprintf('Full-period return error: %.3e\n', return_error);

    figure('Name', 'CR3BP halo correction', 'Color', 'w');
    layout = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    residual_axes = nexttile(layout);
    iterations = 0:info.iterations;
    semilogy(residual_axes, iterations, ...
             max(info.residual_history, realmin), '-o', 'LineWidth', 1.4);
    grid(residual_axes, 'on');
    xlabel(residual_axes, 'Newton iteration');
    ylabel(residual_axes, 'Symmetry residual, infinity norm');
    title(residual_axes, 'Corrector convergence');

    orbit_axes = nexttile(layout);
    hold(orbit_axes, 'on');
    plot3(orbit_axes, orbit(1, :), orbit(2, :), orbit(3, :), ...
          'LineWidth', 1.5, 'DisplayName', 'Corrected orbit');
    scatter3(orbit_axes, state_0(1), state_0(2), state_0(3), ...
             45, 'k', 'filled', 'DisplayName', 'Start');
    scatter3(orbit_axes, orbit(1, end), orbit(2, end), orbit(3, end), ...
             45, 'r', 'DisplayName', 'End');
    scatter3(orbit_axes, -mu, 0, 0, 55, [0.2, 0.35, 0.8], ...
             'filled', 'DisplayName', 'Earth');
    scatter3(orbit_axes, 1 - mu, 0, 0, 65, [0.5, 0.5, 0.5], ...
             'filled', 'DisplayName', 'Moon');
    axis(orbit_axes, 'equal');
    grid(orbit_axes, 'on');
    view(orbit_axes, 3);
    xlabel(orbit_axes, 'x');
    ylabel(orbit_axes, 'y');
    zlabel(orbit_axes, 'z');
    title(orbit_axes, sprintf('Corrected halo, P = %.8f', period));
    legend(orbit_axes, 'Location', 'best');
    title(layout, sprintf('CR3BP halo correction (return error %.2e)', ...
                          return_error));

    result = struct('state_0', state_0, 'period', period, 'info', info, ...
                    'return_error', return_error, 'orbit', orbit, ...
                    'sample_times', sample_times);
end
