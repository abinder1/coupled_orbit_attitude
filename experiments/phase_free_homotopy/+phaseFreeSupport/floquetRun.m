% Copyright (c) 2026 Andrew Binder

function run = floquetRun(setup, basis, weights, name, options)
    % FLOQUETRUN Continue one Floquet-metric case and write its report.
    %   run = phaseFreeSupport.floquetRun(setup, basis, weights, name,
    %   Name=Value) continues the phase-free homotopy of setup
    %   (phaseFreeSupport.buildSetup) with the Floquet metric W_F = Z' D Z,
    %   D = diag(weights) (eq:pff-metric, phaseFreeSupport.floquetMetric), and
    %   start pins for every zero weight (eq:pff-mode-pins,
    %   phaseFreeSupport.floquetPins). It writes to output_folder: log.txt
    %   (console log), result.mat, report.md and figures (Floquet
    %   coefficients c_i(tau), delta and sigma, trajectory vs halo, cost
    %   along epsilon).
    %   Name-value options: output_folder (required), m_sigma
    %   (setup.m_sigma), continuation (setup.options.continuation),
    %   euclidean_result ('' or path to the sibling's result .mat for the
    %   comparison), notes (string array of extra report lines), and
    %   continuation_args (cell of extra continuePhaseFree arguments).
    %   (docs/derivations/phase_free_homotopy_floquet.tex)
    arguments
        setup (1, 1) struct
        basis (1, 1) struct
        weights (1, 6) double {mustBeNonnegative}
        name (1, :) char
        options.output_folder (1, :) char
        options.m_sigma (1, 1) double {mustBePositive} = setup.m_sigma
        options.continuation (1, 1) struct = setup.options.continuation
        options.euclidean_result (1, :) char = ''
        options.notes (:, 1) string = strings(0, 1)
        options.continuation_args (1, :) cell = {}
    end
    folder = options.output_folder;
    if ~isfolder(folder)
        mkdir(folder);
    end
    diary(fullfile(folder, 'log.txt'));
    cleanup = onCleanup(@() diary('off'));
    fprintf('=== Floquet case %s: D = %s, m_sigma = %.6g ===\n', name, ...
            mat2str(weights, 6), options.m_sigma);

    metric_fn = phaseFreeSupport.floquetMetric(basis, weights);
    pins = phaseFreeSupport.floquetPins(basis, weights, setup.theta0);
    fprintf('%d start pins (modes %s).\n', size(pins, 1), mat2str(find(weights == 0)));
    started = tic;
    arguments_list = [{'metric_fn', metric_fn, 'start_pins', pins, ...
                       'm_sigma', options.m_sigma, ...
                       'continuation', options.continuation}, ...
                      options.continuation_args];
    result = phaseFreeSupport.continuePhaseFree(setup, arguments_list{:});
    elapsed = toc(started);
    final = result.path(end);
    fprintf('Stopped at epsilon %.6g (%s) after %.1f s.\n', final.epsilon, ...
            string(result.reason), elapsed);

    coefficients = phaseFreeSupport.floquetCoefficients(setup, basis, ...
                                                        final.states(:), ...
                                                        final.phase(:), ...
                                                        final.epsilon);
    run = struct('name', name, 'weights', weights, 'm_sigma', options.m_sigma, ...
                 'pins', pins, 'result', result, 'coefficients', coefficients, ...
                 'elapsed_seconds', elapsed, 'basis_diagnostics', ...
                 rmfield(basis.diagnostics, 'kappa'));
    save(fullfile(folder, 'result.mat'), 'run', '-v7.3');

    euclidean = loadEuclidean(options.euclidean_result);
    run.cross = crossMetric(setup, run, euclidean, metric_fn);
    save(fullfile(folder, 'result.mat'), 'run', '-v7.3');
    plotFigures(setup, basis, run, euclidean, folder);
    writeReport(setup, basis, run, euclidean, options, folder);
end

function cross = crossMetric(setup, run, euclidean, metric_fn)
    % Each final trajectory scored under both metrics (its own phase delta),
    % and its largest position error |r - h_r(theta)| in km.
    final = run.result.final;
    identity = phaseFreeSupport.euclideanMetric(eye(6));
    under_identity = phaseFreeSupport.evaluateCost(setup, final.states(:), ...
                                                   final.phase(:), final.epsilon, ...
                                                   'metric_fn', identity, ...
                                                   'm_sigma', run.m_sigma);
    cross.floquet_J_floquet = final.evaluation.J;
    cross.floquet_J_identity = under_identity.J;
    cross.floquet_position_km = positionKm(setup, final.evaluation);
    if isempty(euclidean) || ~isfield(euclidean, 'final') || ...
       euclidean.final.epsilon ~= final.epsilon
        return
    end
    states = euclidean.final.states(:);
    phase = euclidean.final.phase(:);
    euclid_identity = phaseFreeSupport.evaluateCost(setup, states, phase, ...
                                                    final.epsilon, ...
                                                    'metric_fn', identity, ...
                                                    'm_sigma', run.m_sigma);
    euclid_floquet = phaseFreeSupport.evaluateCost(setup, states, phase, ...
                                                   final.epsilon, ...
                                                   'metric_fn', metric_fn, ...
                                                   'm_sigma', run.m_sigma);
    cross.euclidean_J_identity = euclid_identity.J;
    cross.euclidean_J_floquet = euclid_floquet.J;
    cross.euclidean_position_km = positionKm(setup, euclid_identity);
end

function value = positionKm(setup, evaluation)
    nodes = evaluation.nodes;
    reference = phaseFreeSupport.fourierEval(setup.fit, nodes.theta);
    value = max(vecnorm(nodes.position - reference(1:3, :))) * ...
            setup.options.length_scale;
end

function euclidean = loadEuclidean(file)
    % The sibling's saved continuation result, if it exists.
    euclidean = [];
    if isempty(file) || ~isfile(file)
        return
    end
    loaded = load(file);
    names = fieldnames(loaded);
    for k = 1:numel(names)
        value = loaded.(names{k});
        if isstruct(value) && isfield(value, 'history')
            euclidean = value;
            euclidean.file = file;
            return
        end
        if isstruct(value) && isfield(value, 'result') && ...
           isfield(value.result, 'history')
            euclidean = value.result;
            euclidean.file = file;
            return
        end
    end
end

function plotFigures(setup, basis, run, euclidean, folder)
    co = run.coefficients;
    tau = co.t - setup.tau1;
    labels = {'c_1 phase', 'c_2 family', 'c_3 center', 'c_4 center', ...
              'c_5 unstable', 'c_6 stable'};
    figure_handle = figure('Visible', 'off', 'Position', [0, 0, 900, 900]);
    for i = 1:6
        subplot(6, 1, i);
        plot(tau, co.c(i, :), 'LineWidth', 1);
        ylabel(labels{i});
        grid on;
        if run.weights(i) == 0
            title(sprintf('%s (d = 0, pinned at start)', labels{i}));
        else
            title(sprintf('%s (d = %.3g)', labels{i}, run.weights(i)));
        end
    end
    xlabel('\tau - \tau_1 (solver time)');
    exportgraphics(figure_handle, fullfile(folder, 'floquet_coefficients.png'));
    close(figure_handle);

    final = run.result.final;
    nodes = final.evaluation.nodes;
    figure_handle = figure('Visible', 'off', 'Position', [0, 0, 900, 600]);
    subplot(2, 1, 1);
    plot(nodes.t - setup.tau1, nodes.delta, 'LineWidth', 1);
    ylabel('\delta (Kepler time)');
    grid on;
    title(sprintf('Phase correction at \\epsilon = %.4g', final.epsilon));
    subplot(2, 1, 2);
    plot(nodes.t - setup.tau1, nodes.sigma, 'LineWidth', 1);
    ylabel('\sigma');
    xlabel('\tau - \tau_1 (solver time)');
    grid on;
    exportgraphics(figure_handle, fullfile(folder, 'delta_sigma.png'));
    close(figure_handle);

    figure_handle = figure('Visible', 'off', 'Position', [0, 0, 800, 700]);
    halo = deval(basis.stm, linspace(0, basis.period, 400), 1:3);
    plot3(halo(1, :), halo(2, :), halo(3, :), 'k-', 'LineWidth', 1.5);
    hold on;
    states = co.S + phaseFreeSupport.fourierEval(setup.fit, co.theta);
    plot3(states(1, :), states(2, :), states(3, :), '.-', 'MarkerSize', 6);
    axis equal;
    grid on;
    legend('CR3BP halo', sprintf('L x at \\epsilon = %.4g (nodes)', final.epsilon));
    xlabel('x');
    ylabel('y');
    zlabel('z');
    title('Trajectory (scaled, pulsating frame) vs halo');
    exportgraphics(figure_handle, fullfile(folder, 'trajectory.png'));
    close(figure_handle);

    history = run.result.history;
    figure_handle = figure('Visible', 'off', 'Position', [0, 0, 800, 500]);
    semilogy(history.epsilon, history.cost, 'o-', 'DisplayName', ...
             sprintf('Floquet %s', run.name));
    hold on;
    if ~isempty(euclidean)
        semilogy(euclidean.history.epsilon, euclidean.history.cost, 's-', ...
                 'DisplayName', 'Euclidean');
    end
    xlabel('\epsilon');
    ylabel('J');
    grid on;
    legend('Location', 'best');
    title('Cost along the continuation');
    exportgraphics(figure_handle, fullfile(folder, 'cost_vs_epsilon.png'));
    close(figure_handle);
end

function writeReport(setup, basis, run, euclidean, options, folder)
    result = run.result;
    history = result.history;
    co = run.coefficients;
    d = basis.diagnostics;
    file = fopen(fullfile(folder, 'report.md'), 'w');
    closer = onCleanup(@() fclose(file));
    w = @(varargin) fprintf(file, varargin{:});
    w('# Floquet phase-free homotopy: case %s\n\n', run.name);
    w('Generated %s by `experiments/phase_free_homotopy/phaseFreeFloquet.m`. ', ...
      char(datetime('now')));
    w('Derivation: `docs/derivations/phase_free_homotopy_floquet.tex`.\n\n');
    w('## Outcome\n\n');
    w('- Reached epsilon = %.6g; converged = %d; reason: %s.\n', ...
      result.path(end).epsilon, result.converged, string(result.reason));
    w('- Accepted points: %d; wall time %.1f s.\n\n', numel(result.path), ...
      run.elapsed_seconds);

    w('## Settings\n\n');
    w('| Setting | Value |\n|---|---|\n');
    w('| D = diag(d1, d2, dc, dc, du, ds) | %s |\n', mat2str(run.weights, 6));
    w('| m_sigma | %.6g |\n', run.m_sigma);
    w('| start pins (modes) | %s |\n', mat2str(find(run.weights == 0)));
    w('| T (solver time) | %.6g |\n', setup.duration);
    w('| segments n, LGL degree q | %d, %d |\n', setup.n, setup.q);
    w('| theta0 | %.6g |\n', setup.theta0);
    w('| tau1 (perigee) | %.9g |\n', setup.tau1);
    w('| halo period P_K, mu | %.12g, %.15g |\n', basis.period, basis.mu);
    w('| Fourier samples of Z | %d |\n', 2 * (size(basis.zfit.A, 2) + 1));
    w('| continuation | %s |\n', structText(options.continuation));
    w('| residual / step tolerance | %.3g / %.3g |\n\n', ...
      result.settings.residual_tolerance, result.settings.step_tolerance);
    for k = 1:numel(options.notes)
        w('- %s\n', options.notes(k));
    end
    w('\n## Floquet basis (DE440 mass ratio)\n\n');
    w('- Multipliers: %s.\n', mat2str(basis.multipliers.', 6));
    w('- beta %.6g, nu %.6g, mu_u %.6g, mu_s %.6g (Kepler time).\n', basis.beta, ...
      basis.nu, basis.mu_u, basis.mu_s);
    w('- kappa(E) over the samples %.3g to %.3g.\n', d.kappa_min, d.kappa_max);
    w(['- max |Z E - I| off-sample %.2e; |Z h'' - e1| %.2e; periodicity %.2e; ', ...
       'decoupling %.2e.\n\n'], d.inverse_error, d.dual_flow_error, ...
      d.periodicity_error, d.decoupling_error);

    w('## Path\n\n');
    w(['| epsilon | J | constraint | stationarity | max abs sigma | max abs S | ', ...
       'min reduced eig | max reduced eig |\n|---|---|---|---|---|---|---|---|\n']);
    for k = 1:height(history)
        w('| %.4g | %.4e | %.2e | %.2e | %.3e | %.3e | %.3e | %.3e |\n', ...
          history.epsilon(k), history.cost(k), history.constraint_norm(k), ...
          history.stationarity_norm(k), history.sigma_max(k), history.max_error(k), ...
          history.min_reduced_eig(k), history.max_reduced_eig(k));
    end
    start = result.start;
    w(['\nStart: closed-form KKT residual %.3e; Newton-corrected %d; after %.3e ', ...
       '(state shift %.3e).\n'], start.residual_before, start.corrected, ...
      start.residual_after, start.state_shift);
    log = result.log;
    w('\nAttempts %d, accepted %d, rejected %d.\n\n', height(log), ...
      sum(log.accepted), sum(~log.accepted));
    w('| attempt | step | epsilon | iterations | accepted | reason |\n');
    w('|---|---|---|---|---|---|\n');
    for k = 1:height(log)
        w('| %d | %.4g | %.6f | %d | %d | %s |\n', log.attempt(k), log.step(k), ...
          log.epsilon(k), log.iterations(k), log.accepted(k), string(log.reason(k)));
    end
    w('\n## Final trajectory\n\n');
    final = result.final;
    w('- J = %.6e at epsilon = %.6g.\n', final.evaluation.J, final.epsilon);
    w('- Continuity: max |c| = %.3e.\n', max(abs(final.evaluation.c)));
    w('- max |sigma| = %.4e, sigma(end) = %.3e; max |delta| = %.4e.\n', ...
      final.evaluation.sigma_max, final.evaluation.sigma_end, max(abs(co.delta)));
    w('- Smallest reduced-Hessian eigenvalue %.4e (largest %.4e).\n', ...
      history.min_reduced_eig(end), history.max_reduced_eig(end));
    w('\nFloquet coefficients c = Z(theta) S over the final trajectory:\n\n');
    w('| mode | weight | max abs c | rms c | c at start | c at end |\n');
    w('|---|---|---|---|---|---|\n');
    names = {'1 phase', '2 family', '3 center', '4 center', '5 unstable', '6 stable'};
    for i = 1:6
        w('| %s | %.3g | %.3e | %.3e | %.3e | %.3e |\n', names{i}, run.weights(i), ...
          max(abs(co.c(i, :))), sqrt(mean(co.c(i, :).^2)), co.c(i, 1), co.c(i, end));
    end
    w('\nmax |S| = %.4e, rms |S| = %.4e.\n', max(co.error_norm), ...
      sqrt(mean(co.error_norm.^2)));

    w('\n## Comparison with the Euclidean run\n\n');
    if isempty(euclidean)
        w('No Euclidean result was found.\n');
    else
        eh = euclidean.history;
        w('Source: `%s`.\n\n', euclidean.file);
        w('| | Floquet %s | Euclidean |\n|---|---|---|\n', run.name);
        w('| final epsilon | %.6g | %.6g |\n', history.epsilon(end), eh.epsilon(end));
        w('| accepted points | %d | %d |\n', height(history), height(eh));
        w('| final J | %.4e | %.4e |\n', history.cost(end), eh.cost(end));
        w('| max abs sigma | %.4e | %.4e |\n', history.sigma_max(end), ...
          eh.sigma_max(end));
        w('| max abs S | %.4e | %.4e |\n', history.max_error(end), eh.max_error(end));
        w('| min reduced eig | %.4e | %.4e |\n', history.min_reduced_eig(end), ...
          eh.min_reduced_eig(end));
        cross = run.cross;
        if isfield(cross, 'euclidean_J_identity')
            w('| J under W = I (own delta) | %.4e | %.4e |\n', ...
              cross.floquet_J_identity, cross.euclidean_J_identity);
            w('| J under this W_F (own delta) | %.4e | %.4e |\n', ...
              cross.floquet_J_floquet, cross.euclidean_J_floquet);
            w('| max position error vs h(theta) (km) | %.1f | %.1f |\n', ...
              cross.floquet_position_km, cross.euclidean_position_km);
        end
    end
    w('\n## Figures\n\n');
    w('- `floquet_coefficients.png`: c_i(tau) per mode at the final point.\n');
    w('- `delta_sigma.png`: phase correction delta and rate error sigma.\n');
    w('- `trajectory.png`: scaled trajectory at the quadrature nodes vs the halo.\n');
    w('- `cost_vs_epsilon.png`: J along the accepted path.\n');
end

function text = structText(value)
    names = fieldnames(value);
    parts = strings(1, numel(names));
    for k = 1:numel(names)
        item = value.(names{k});
        if isnumeric(item) || islogical(item)
            parts(k) = sprintf('%s=%s', names{k}, mat2str(item, 4));
        else
            parts(k) = sprintf('%s=<%s>', names{k}, class(item));
        end
    end
    text = char(strjoin(parts, ', '));
end
