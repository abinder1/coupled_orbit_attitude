% Copyright (c) 2026 Andrew Binder

function result = haloCorrectionDemo()
    % HALOCORRECTIONDEMO Compare halo corrections at JPL and DE440 mass ratios.
    %   result = haloCorrectionDemo() corrects and propagates the configured
    %   halo seed for both mass ratios, plots their residual histories and
    %   full-period orbits, and returns both correction results.
    %   Figures follow plot_modes below; saved ones go to runs/ephemeris_halo/.
    %   Clears its local workspace and command window and closes open figures.
    clear;
    clc;
    close('all');

    experiment_folder = fileparts(mfilename('fullpath'));
    root_folder = fileparts(fileparts(experiment_folder));
    addpath(fullfile(root_folder, 'toolbox'));

    % Each figure is "off", "show" (on screen), "save" (to file, hidden) or "both".
    options.plot_modes = struct('comparison', "show");
    options.output_folder = coa.figures.outputFolder("ephemeris_halo");
    coa.figures.checkModes(options.plot_modes, fieldnames(options.plot_modes));

    config = coa.sim.ScenarioConfig();
    % JPL's published Earth-Moon mass ratio, and the one from the DE440 GMs
    % (km^3/s^2) that the ephemeris dynamics use.
    mu_jpl = coa.orbit.jplMassRatio();
    de440_gm = struct('earth_gm', 398600.435507, 'moon_gm', 4902.800118);
    mu_de440 = coa.orbit.massRatioFromGm(de440_gm);
    period_guess = config.halo_period;
    solver_options = odeset('AbsTol', 1e-13, 'RelTol', 1e-13);
    jpl = correctAndPropagate(config.halo_state, period_guess, mu_jpl, ...
                              solver_options);
    de440 = correctAndPropagate(config.halo_state, period_guess, mu_de440, ...
                                solver_options);

    reportCase('JPL', jpl);
    reportCase('DE440', de440);

    plotComparison(jpl, de440, mu_jpl, options);

    result = struct('jpl', jpl, 'de440', de440);
end

function case_result = correctAndPropagate(guess, period_guess, mu, solver_options)
    % Correct the seed at one mass ratio and propagate one full period to measure the
    % return error.
    [state_0, period, info] = ...
        coa.orbit.correctHalo(guess, period_guess, mu);
    rhs = @(time, state) [state(4:6); coa.orbit.cr3bp(state, mu)];
    solution = ode113(rhs, [0, period], state_0, solver_options);
    sample_times = linspace(0, period, 1000);
    orbit = deval(solution, sample_times);
    return_error = norm(orbit(:, end) - state_0, Inf);
    case_result = struct('mu', mu, 'state_0', state_0, 'period', period, ...
                         'info', info, 'return_error', return_error, ...
                         'orbit', orbit, 'sample_times', sample_times);
end

function reportCase(label, case_result)
    % Print one mass ratio's correction summary.
    fprintf([ ...
             '%s mu = %.12f, period = %.12f, iterations = %d, ' ...
             'symmetry residual = %.3e, return error = %.3e\n'], ...
            label, case_result.mu, case_result.period, ...
            case_result.info.iterations, case_result.info.final_residual, ...
            case_result.return_error);
end

function plotComparison(jpl, de440, mu_jpl, options)
    % PLOTCOMPARISON Plot both cases' residual histories and corrected orbits.
    % jpl and de440 are correctAndPropagate results; mu_jpl places the
    % reference Earth and Moon markers.
    if string(options.plot_modes.comparison) == "off"
        return
    end
    series = coa.figures.palette().series;
    jpl_color = series(1, :);
    de440_color = series(2, :);
    fig = coa.figures.create(options.plot_modes.comparison, ...
                             'Name', 'CR3BP halo correction: JPL vs. DE440', ...
                             'Color', 'w');
    layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    residual_axes = nexttile(layout);
    hold(residual_axes, 'on');
    semilogy(residual_axes, 0:jpl.info.iterations, ...
             max(jpl.info.residual_history, realmin), '-o', ...
             'Color', jpl_color, 'LineWidth', 1.4, 'DisplayName', 'JPL mu');
    semilogy(residual_axes, 0:de440.info.iterations, ...
             max(de440.info.residual_history, realmin), '-s', ...
             'Color', de440_color, 'LineWidth', 1.4, 'DisplayName', 'DE440 mu');
    % hold on keeps the axes linear, even for semilogy.
    set(residual_axes, 'YScale', 'log');
    grid(residual_axes, 'on');
    xlabel(residual_axes, 'Newton iteration');
    ylabel(residual_axes, 'Symmetry residual, infinity norm');
    title(residual_axes, 'Corrector residual history');
    legend(residual_axes, 'Location', 'best');

    orbit_axes = nexttile(layout);
    hold(orbit_axes, 'on');
    plot3(orbit_axes, jpl.orbit(1, :), jpl.orbit(2, :), jpl.orbit(3, :), ...
          'Color', jpl_color, 'LineWidth', 1.5, 'DisplayName', 'JPL mu');
    plot3(orbit_axes, de440.orbit(1, :), de440.orbit(2, :), de440.orbit(3, :), ...
          'Color', de440_color, 'LineWidth', 1.5, 'DisplayName', 'DE440 mu');
    scatter3(orbit_axes, jpl.state_0(1), jpl.state_0(2), jpl.state_0(3), ...
             45, jpl_color, 'filled', 'DisplayName', 'JPL start');
    scatter3(orbit_axes, jpl.orbit(1, end), jpl.orbit(2, end), ...
             jpl.orbit(3, end), 55, jpl_color, 'x', 'DisplayName', 'JPL end');
    scatter3(orbit_axes, de440.state_0(1), de440.state_0(2), ...
             de440.state_0(3), 45, de440_color, 'filled', ...
             'DisplayName', 'DE440 start');
    scatter3(orbit_axes, de440.orbit(1, end), de440.orbit(2, end), ...
             de440.orbit(3, end), 55, de440_color, 'x', ...
             'DisplayName', 'DE440 end');
    scatter3(orbit_axes, -mu_jpl, 0, 0, 55, [0.2, 0.35, 0.8], ...
             'filled', 'DisplayName', 'Earth (reference)');
    scatter3(orbit_axes, 1 - mu_jpl, 0, 0, 65, [0.5, 0.5, 0.5], ...
             'filled', 'DisplayName', 'Moon (reference)');
    axis(orbit_axes, 'equal');
    grid(orbit_axes, 'on');
    view(orbit_axes, 3);
    xlabel(orbit_axes, 'x');
    ylabel(orbit_axes, 'y');
    zlabel(orbit_axes, 'z');
    title(orbit_axes, 'Corrected full-period orbits');
    legend(orbit_axes, 'Location', 'best');
    title(layout, 'Halo correction at JPL and DE440 mu values');
    coa.figures.finish(fig, options, 'comparison');
end
