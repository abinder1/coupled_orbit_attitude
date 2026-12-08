% Copyright (c) 2026 Andrew Binder

function curve = haloCurve(halo_state, period, mu, options)
    % HALOCURVE Build a periodic CR3BP halo evaluator in Kepler time.
    %   curve = coa.orbit.haloCurve(halo_state, period, mu) accepts a 6-by-1
    %   corrected rotating CR3BP state and its positive Kepler-time period.
    %   The halo must close to 1e-11 in the state infinity norm.
    %   [h, h_prime, h_second] = curve.evaluate(theta) evaluates row-vector
    %   phases, wrapped modulo period, as 6-by-n states and derivatives.
    %   curve.sample_times and curve.sample_states contain one period's grid,
    %   including both endpoints. 'samples' sets its interval count (default 256).
    %   Local propagations are restarted at the nearest grid sample; numerical
    %   integration and closure errors can produce small jumps at grid seams.
    %   Implements eq:hh-halo-curve (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        halo_state (6, 1) double {mustBeReal, mustBeFinite}
        period (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        mu (1, 1) double {mustBeReal, mustBeFinite, ...
                          mustBeInRange(mu, 0, 1, 'exclusive')}
        options.samples (1, 1) double ...
            {mustBeReal, mustBeFinite, mustBeInteger, ...
             mustBeGreaterThanOrEqual(options.samples, 2)} = 256
    end

    sample_times = linspace(0, period, options.samples + 1);
    solver_options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    rhs = @(~, state) [state(4:6); coa.orbit.cr3bp(state, mu)];
    [times, states] = ode113(rhs, sample_times, halo_state, solver_options);
    if numel(times) ~= numel(sample_times) || any(~isfinite(states), 'all')
        error('coa:orbit:haloCurve:IntegrationFailed', ...
              'The one-period CR3BP propagation did not complete.');
    end
    sample_states = states.';
    mismatch = norm(sample_states(:, end) - halo_state, Inf);
    if mismatch > 1e-11
        error('coa:orbit:haloCurve:NotPeriodic', ...
              'The halo does not close after one revolution (state mismatch %.3g).', ...
              mismatch);
    end

    curve = struct('period', period, 'sample_times', sample_times, ...
                   'sample_states', sample_states, ...
                   'evaluate', @(theta) evaluateCurve(theta, sample_times, ...
                                                      sample_states, mu));
end

function [states, first, second] = evaluateCurve(theta, sample_times, sample_states, mu)
    arguments
        theta (1, :) double {mustBeReal, mustBeFinite}
        sample_times (1, :) double
        sample_states (6, :) double
        mu (1, 1) double
    end

    period = sample_times(end);
    wrapped = mod(theta, period);
    intervals = numel(sample_times) - 1;
    nearest = min(round(wrapped / period * intervals) + 1, intervals + 1);
    solver_options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    states = zeros(6, numel(theta));
    if nargout > 1
        first = zeros(6, numel(theta));
    end
    if nargout > 2
        second = zeros(6, numel(theta));
    end
    for k = 1:numel(theta)
        index = nearest(k);
        state = sample_states(:, index);
        start = sample_times(index);
        if wrapped(k) ~= start
            rhs = @(~, x) [x(4:6); coa.orbit.cr3bp(x, mu)];
            [times, values] = ode113(rhs, [start, wrapped(k)], state, solver_options);
            if times(end) ~= wrapped(k) || any(~isfinite(values(end, :)))
                error('coa:orbit:haloCurve:IntegrationFailed', ...
                      'The local CR3BP propagation did not reach phase %.17g.', ...
                      wrapped(k));
            end
            state = values(end, :).';
        end
        states(:, k) = state;
        if nargout > 2
            [acceleration, da_dp, da_dv] = coa.orbit.cr3bp(state, mu);
            first(:, k) = [state(4:6); acceleration];
            second(:, k) = [first(4:6, k); ...
                            da_dp * first(1:3, k) + da_dv * first(4:6, k)];
        elseif nargout > 1
            first(:, k) = [state(4:6); coa.orbit.cr3bp(state, mu)];
        end
    end
end
