% Copyright (c) 2026 Andrew Binder

function [states, covariances, info] = ...
        kalmanBucyFilter(times, initial_state, initial_covariance, record, ...
                         dynamics, measurement_model, switch_rate, options)
    % KALMANBUCYFILTER Run the extended Kalman-Bucy filter in two phases.
    %   [states, covariances] = coa.filter.kalmanBucyFilter(times, ...
    %       initial_state, initial_covariance, record, dynamics, ...
    %       measurement_model, switch_rate)
    %   integrates the robust (pathwise) Kalman-Bucy filter from times(1) to
    %   times(end) with MATLAB's ODE solvers and returns the estimate and
    %   covariance at every entry of times.
    %
    %   A large prior makes the measurement term -P H' R^-1 H P fast: its
    %   rate is the largest eigenvalue of H P H' R^-1, about P / R. The run
    %   has two phases:
    %     transient  from times(1) until that rate falls to switch_rate (a
    %                terminal event), in transient_form with transient_solver;
    %     steady     from the switch to times(end), in steady_form with
    %                steady_solver.
    %   The transient is skipped when the rate starts at or below switch_rate.
    %
    %   Forms (the covariance representation each phase integrates):
    %     "covariance"   [xi; P(:)], coa.filter.kalmanBucyRobust (eq:kb-robust).
    %     "information"  [eta; I(:)] with I = P^-1,
    %                    coa.filter.kalmanBucyInformation
    %                    (eq:kb-information-robust); not stiff for a large
    %                    prior.
    %     "square_root"  [xi; S(:)] with P = S S',
    %                    coa.filter.kalmanBucySquareRoot (eq:kb-sqrt); keeps P
    %                    positive semidefinite by construction.
    %     "hamiltonian"  [xi; X(:); Y(:)] with P = Y X^-1,
    %                    coa.filter.kalmanBucyHamiltonian (eq:kb-hamiltonian);
    %                    linear, so not stiff for a large prior. Restarted with
    %                    X = I, Y = P at every breakpoint to bound the growth
    %                    of X.
    %
    %   Name-value options:
    %     transient_form     Default "information": accurate and cheap
    %                        through the gain collapse with ode45 (see the
    %                        method comparison in experiments/kalman_bucy).
    %     steady_form        Default "covariance".
    %     transient_solver   ODE solver handle, default @ode45. Avoid implicit
    %                        solvers with "hamiltonian": they step over the
    %                        gain-collapse spike in -K-dot z~ (eq:kb-hamiltonian).
    %     steady_solver      ODE solver handle, default @ode45.
    %     transient_options, steady_options
    %                        odeset structs, merged over the defaults: RelTol
    %                        1e-10; AbsTol 1e-12 on the state and, on the
    %                        covariance representation, 1e-26 on P, 1e-12 sqrt(P_ii)
    %                        on S_ij, 1e-12 sqrt(I_ii I_jj) on I_ij (1e-12 I_ii on
    %                        eta_i), and 1e-12 on X with 1e-12 sqrt(P_ii P_jj)
    %                        on Y_ij, scaled at the start of each solver
    %                        restart. The record is rough (it carries the
    %                        measurement noise), so set MaxStep to its
    %                        sampling interval.
    %     abs_tol_scale      Positive factor on those default AbsTol values
    %                        (default 1), e.g. RelTol / 1e-10 when sweeping
    %                        RelTol; an AbsTol in the options overrides it.
    %     breakpoints        Times where the record's derivative jumps (its
    %                        sample times, for a linearly interpolated record).
    %                        Both phases restart the solver at each one, so no
    %                        step straddles a kink; ODE solvers assume a smooth
    %                        right-hand side and otherwise reject many steps.
    %                        Default: none.
    %
    %   [___, info] = coa.filter.kalmanBucyFilter(___) also returns
    %     switch_time        Start of the steady phase (times(1) when the
    %                        transient was skipped, times(end) when it never
    %                        switched).
    %     transient_stats    Solver statistics (nsteps, nfailed, nfevals, npds,
    %                        ndecomps, nsolves) of the transient, summed over
    %                        its restarts; empty if skipped.
    %     steady_stats       The same for the steady phase; empty if not
    %                        reached.
    %     transient_seconds, steady_seconds
    %                        Wall-clock time of each phase.
    %
    %   Inputs:
    %     times               1-by-N increasing output times, times(1) the start.
    %     initial_state       n-by-1 x-hat at times(1).
    %     initial_covariance  n-by-n P at times(1), symmetric positive definite.
    %     record, dynamics, measurement_model
    %                         As in coa.filter.kalmanBucyRobust (H and R
    %                         constant, R a power spectral density).
    %     switch_rate         Positive scalar, 1 / (time unit): the measurement
    %                         rate at which the transient phase ends.
    %
    %   Outputs:
    %     states       n-by-N estimates x-hat at times.
    %     covariances  n-by-n-by-N symmetrized covariances at times.
    %
    %   Implements eq:kb-robust, eq:kb-information-robust, eq:kb-sqrt,
    %   eq:kb-hamiltonian, eq:riccati (docs/derivations/ekf_equations.tex).
    arguments
        times (1, :) double {mustBeReal, mustBeFinite, mustBeNonempty}
        initial_state (:, 1) double {mustBeReal, mustBeFinite}
        initial_covariance (:, :) double {mustBeReal, mustBeFinite}
        record (1, 1) function_handle
        dynamics (1, 1) function_handle
        measurement_model (1, 1) function_handle
        switch_rate (1, 1) double {mustBeReal, mustBePositive}
        options.transient_form (1, 1) string {mustBeForm} = "information"
        options.steady_form (1, 1) string {mustBeForm} = "covariance"
        options.transient_solver (1, 1) function_handle = @ode45
        options.steady_solver (1, 1) function_handle = @ode45
        options.transient_options (1, 1) struct = struct()
        options.steady_options (1, 1) struct = struct()
        options.breakpoints (1, :) double {mustBeReal, mustBeFinite} = []
        options.abs_tol_scale (1, 1) double {mustBeReal, mustBePositive} = 1
    end

    if any(diff(times) <= 0)
        error('coa:filter:kalmanBucyFilter:Times', 'times must increase.');
    end
    n = numel(initial_state);
    if ~isequal(size(initial_covariance), [n, n])
        error('coa:filter:kalmanBucy:SizeMismatch', ...
              'initial_covariance must be %d-by-%d.', n, n);
    end

    [~, measurement_jacobian, noise_density] = measurement_model(initial_state);
    transient = formSpec(options.transient_form, n, record, dynamics, ...
                         measurement_model, measurement_jacobian, noise_density);
    steady = formSpec(options.steady_form, n, record, dynamics, ...
                      measurement_model, measurement_jacobian, noise_density);

    info.switch_time = times(1);
    info.transient_stats = [];
    info.steady_stats = [];
    info.transient_seconds = 0;
    info.steady_seconds = 0;
    segments = struct('solution', {}, 'rhs', {});

    % Transient phase, in its form, until the measurement rate falls to
    % switch_rate.
    current_state = initial_state;
    current_covariance = initial_covariance;
    if measurementRate(initial_covariance, measurement_jacobian, noise_density) > ...
            switch_rate
        [offset_record, ~] = record(times(1));
        packed = transient.pack(initial_state, initial_covariance, offset_record);
        event = @(~, y) switchEvent(transient.covariance_of(y), ...
                                    measurement_jacobian, noise_density, ...
                                    switch_rate);

        timer = tic;
        [pieces, info.transient_stats] = ...
            integratePiecewise(options.transient_solver, transient, ...
                               times([1, end]), packed, ...
                               options.transient_options, event, ...
                               options.breakpoints, options.abs_tol_scale);
        info.transient_seconds = toc(timer);
        info.switch_time = pieces{end}.x(end);
        segments = [segments, struct('solution', pieces, 'rhs', {transient.rhs})];
        [~, current_state, current_covariance] = ...
            transient.rhs(pieces{end}.x(end), pieces{end}.y(:, end));
    end

    % Steady phase in its form, from the transient's final estimate.
    if info.switch_time < times(end)
        [offset_record, ~] = record(info.switch_time);
        packed = steady.pack(current_state, current_covariance, offset_record);
        timer = tic;
        [pieces, info.steady_stats] = ...
            integratePiecewise(options.steady_solver, steady, ...
                               [info.switch_time, times(end)], packed, ...
                               options.steady_options, [], options.breakpoints, ...
                               options.abs_tol_scale);
        info.steady_seconds = toc(timer);
        segments = [segments, struct('solution', pieces, 'rhs', {steady.rhs})];
    end

    % Evaluate each output time on the first segment that reaches it.
    states = zeros(n, numel(times));
    covariances = zeros(n, n, numel(times));
    segment_ends = arrayfun(@(s) s.solution.x(end), segments);
    for k = 1:numel(times)
        segment = segments(find(segment_ends >= times(k), 1));
        [~, states(:, k), covariances(:, :, k)] = ...
            segment.rhs(times(k), deval(segment.solution, times(k)));
    end
end

function spec = formSpec(form, n, record, dynamics, measurement_model, ...
                         measurement_jacobian, noise_density)
    % Handles for one form: rhs (the right-hand side), pack (x-hat, P, z~ to
    % the packed vector), covariance_of (packed vector to P), tolerance
    % (default AbsTol for a piece starting at a packed vector), and repack
    % (applied at each solver restart).
    weighted_jacobian = (noise_density \ measurement_jacobian)';
    robust = @(x, P, z) x - (noise_density \ (measurement_jacobian * P))' * z;
    spec.repack = @(y) y;
    switch form
        case "covariance"
            spec.rhs = @(t, y) coa.filter.kalmanBucyRobust(t, y, record, dynamics, ...
                                                           measurement_model);
            spec.pack = @(x, P, z) [robust(x, P, z); P(:)];
            spec.covariance_of = @(y) symmetric(y(n + 1:end), n);
            spec.tolerance = @(y) [1e-12 * ones(n, 1); 1e-26 * ones(n^2, 1)];
        case "information"
            spec.rhs = @(t, y) coa.filter.kalmanBucyInformation(t, y, record, ...
                                                                dynamics, ...
                                                                measurement_model);
            spec.pack = @(x, P, z) packInformation(x, P, z, weighted_jacobian);
            spec.covariance_of = @(y) inv(symmetric(y(n + 1:end), n));
            spec.tolerance = @(y) informationTolerance(y, n);
        case "square_root"
            spec.rhs = @(t, y) coa.filter.kalmanBucySquareRoot(t, y, record, ...
                                                               dynamics, ...
                                                               measurement_model);
            spec.pack = @(x, P, z) [robust(x, P, z); lowerFactor(P)];
            spec.covariance_of = @(y) squareOf(y(n + 1:end), n);
            spec.tolerance = @(y) squareRootTolerance(y, n);
        case "hamiltonian"
            spec.rhs = @(t, y) coa.filter.kalmanBucyHamiltonian(t, y, record, ...
                                                                dynamics, ...
                                                                measurement_model);
            spec.pack = @(x, P, z) [robust(x, P, z); reshape(eye(n), [], 1); P(:)];
            spec.covariance_of = @(y) ratioOf(y, n);
            spec.tolerance = @(y) hamiltonianTolerance(y, n);
            % Restart with X = I and Y = P; xi does not change.
            spec.repack = @(y) [y(1:n); reshape(eye(n), [], 1); ...
                                reshape(ratioOf(y, n), [], 1)];
    end
end

function packed = packInformation(state, covariance, offset_record, ...
                                  weighted_jacobian)
    % [eta; I(:)] with eta = I x-hat - H' R^-1 z~ (eq:kb-information-robust).
    information = inv(covariance);
    information = (information + information') / 2;
    packed = [information * state - weighted_jacobian * offset_record
              information(:)];
end

function covariance = squareOf(factor, n)
    % P = S S' from the stored factor.
    factor = reshape(factor, n, n);
    covariance = factor * factor';
end

function covariance = ratioOf(packed, n)
    % Symmetrized P = Y X^-1 from [xi; X(:); Y(:)].
    denominator = reshape(packed(n + 1:n + n^2), n, n);
    numerator = reshape(packed(n + n^2 + 1:end), n, n);
    covariance = numerator / denominator;
    covariance = (covariance + covariance') / 2;
end

function tolerance = informationTolerance(packed, n)
    % Information form: I_ij scaled by sqrt(I_ii I_jj) and eta_i by I_ii at
    % the start of the piece, since I spans many orders of magnitude.
    scale = sqrt(abs(diag(symmetric(packed(n + 1:end), n))));
    tolerance = [1e-12 * scale.^2; 1e-12 * reshape(scale * scale', [], 1)];
end

function tolerance = squareRootTolerance(packed, n)
    % Row i of S has norm sqrt(P_ii), so S_ij is scaled by sqrt(P_ii) at the
    % start of the piece; a fixed AbsTol would loosen as the transient
    % shrinks S by orders of magnitude.
    scale = sqrt(abs(diag(squareOf(packed(n + 1:end), n))));
    tolerance = [1e-12 * ones(n, 1); 1e-12 * repmat(scale, n, 1)];
end

function tolerance = hamiltonianTolerance(packed, n)
    % X starts near I; Y_ij scaled by sqrt(P_ii P_jj) at the start of the piece.
    scale = sqrt(abs(diag(ratioOf(packed, n))));
    tolerance = [1e-12 * ones(n, 1); 1e-12 * ones(n^2, 1)
                 1e-12 * reshape(scale * scale', [], 1)];
end

function [pieces, stats] = integratePiecewise(solver, spec, span, packed, ...
                                              overrides, event, breakpoints, ...
                                              abs_tol_scale)
    % Integrate over span, restarting at each breakpoint strictly inside it,
    % until the end or a terminal event. Each piece gets its form's default
    % tolerances (scaled to where it starts) merged under the caller's
    % overrides, and starts from the form's repacking of the previous end.
    % Returns the solution of each piece and the summed solver statistics.
    edges = [span(1), breakpoints(breakpoints > span(1) & breakpoints < span(2)), ...
             span(2)];
    pieces = {};
    stats = struct('nsteps', 0, 'nfailed', 0, 'nfevals', 0, 'npds', 0, ...
                   'ndecomps', 0, 'nsolves', 0);
    for k = 1:numel(edges) - 1
        ode_options = mergeOptions(odeset('RelTol', 1e-10, 'AbsTol', ...
                                          abs_tol_scale * spec.tolerance(packed)), ...
                                   overrides);
        if ~isempty(event)
            ode_options = odeset(ode_options, 'Events', event);
        end
        solution = solver(spec.rhs, edges([k, k + 1]), packed, ode_options);
        pieces{end + 1} = solution; %#ok<AGROW>

        % Sum the counters this solver reports (explicit solvers have no
        % Jacobian or linear-algebra counts; other fields are not counters).
        for field = string(fieldnames(stats))'
            if isfield(solution.stats, field)
                stats.(field) = stats.(field) + solution.stats.(field);
            end
        end
        if isfield(solution, 'ie') && ~isempty(solution.ie)
            break
        end
        packed = spec.repack(solution.y(:, end));
    end
end

function matrix = symmetric(entries, n)
    % Symmetrized n-by-n matrix from its n^2 stored entries.
    matrix = reshape(entries, n, n);
    matrix = (matrix + matrix') / 2;
end

function entries = lowerFactor(covariance)
    % Stored lower Cholesky factor S of P = S S'.
    entries = reshape(chol((covariance + covariance') / 2, 'lower'), [], 1);
end

function value = measurementRate(covariance, measurement_jacobian, noise_density)
    % Largest eigenvalue of H P H' R^-1, from the symmetric pencil (H P H', R).
    projected = measurement_jacobian * covariance * measurement_jacobian';
    value = max(eig((projected + projected') / 2, noise_density, 'chol'));
end

function [value, terminal, direction] = switchEvent(covariance, ...
                                                    measurement_jacobian, ...
                                                    noise_density, switch_rate)
    % Fires once the measurement rate decreases through switch_rate.
    value = measurementRate(covariance, measurement_jacobian, noise_density) - ...
            switch_rate;
    terminal = true;
    direction = -1;
end

function options = mergeOptions(defaults, overrides)
    % odeset defaults overridden by the caller's (possibly empty) options.
    options = defaults;
    if ~isempty(fieldnames(overrides))
        options = odeset(defaults, overrides);
    end
end

function mustBeForm(form)
    % Validates a covariance-form name.
    mustBeMember(form, ["covariance", "information", "square_root", "hamiltonian"]);
end
