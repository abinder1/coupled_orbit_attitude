% Copyright (c) 2026 Andrew Binder

function segment = propagateSegment(start_time, duration, state_0, epsilon, ...
                                    parameters, options)
    % PROPAGATESEGMENT Integrate a homotopy segment and its sensitivities.
    %   segment = coa.shooting.propagateSegment(start_time, duration, state_0,
    %   epsilon, parameters, options) returns final_state, stm, d_depsilon,
    %   d_dduration, and d_dstart. The epoch derivative holds the initial
    %   state and duration fixed and uses a central difference.
    %   options.ode is an odeset struct with scalar AbsTol; options.epoch_step
    %   is positive. Defaults are AbsTol = RelTol = 1e-12 and step = 1e-5.
    %   The prepared ephemeris must cover both shifted integrations.
    %   Implements eq:hh-variational, eq:hh-segment-partials
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        start_time (1, 1) double {mustBeReal, mustBeFinite}
        duration (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        state_0 (6, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        parameters (1, 1) struct
        options (1, 1) struct = struct()
    end

    allowed = {'ode', 'epoch_step'};
    unknown = setdiff(fieldnames(options), allowed);
    if ~isempty(unknown)
        error('coa:shooting:propagateSegment:InvalidOptions', ...
              'Unknown option field(s): %s.', strjoin(unknown, ', '));
    end
    ode_options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
    if isfield(options, 'ode')
        ode_options = odeset(ode_options, options.ode);
    end
    validateattributes(odeget(ode_options, 'AbsTol'), {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'options.ode.AbsTol');
    epoch_step = 1e-5;
    if isfield(options, 'epoch_step')
        epoch_step = options.epoch_step;
    end
    validateattributes(epoch_step, {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, ...
                       mfilename, 'options.epoch_step');
    if ~isfinite(start_time + epoch_step) || ...
            ~isfinite(start_time - epoch_step) || ...
            start_time + epoch_step == start_time || ...
            start_time - epoch_step == start_time
        error('coa:shooting:propagateSegment:InvalidEpochStep', ...
              'The epoch step must produce distinct finite start times.');
    end

    initial = [state_0; reshape(eye(6), [], 1); zeros(6, 1)];
    rhs = @(time, augmented) augmentedDerivative(time, augmented, epsilon, parameters);
    solution = integrate(rhs, start_time, duration, initial, ode_options);
    final = solution.y(:, end);
    final_state = final(1:6);
    state_rhs = @(time, state) ...
        coa.shooting.homotopyDynamics(time, state, epsilon, parameters);
    plus = integrate(state_rhs, start_time + epoch_step, duration, ...
                     state_0, ode_options);
    minus = integrate(state_rhs, start_time - epoch_step, duration, ...
                      state_0, ode_options);
    segment = struct('final_state', final_state, ...
                     'stm', reshape(final(7:42), 6, 6), ...
                     'd_depsilon', final(43:48), ...
                     'd_dduration', state_rhs(start_time + duration, final_state), ...
                     'd_dstart', (plus.y(:, end) - minus.y(:, end)) / ...
                     (2 * epoch_step));
end

function derivative = augmentedDerivative(time, augmented, epsilon, parameters)
    state = augmented(1:6);
    stm = reshape(augmented(7:42), 6, 6);
    sensitivity = augmented(43:48);
    [flow, jacobian, d_depsilon] = ...
        coa.shooting.homotopyDynamics(time, state, epsilon, parameters);
    derivative = [flow; reshape(jacobian * stm, [], 1); ...
                  jacobian * sensitivity + d_depsilon];
end

function solution = integrate(rhs, start_time, duration, initial, ode_options)
    final_time = start_time + duration;
    if ~isfinite(final_time) || final_time <= start_time
        error('coa:shooting:propagateSegment:InvalidTimeSpan', ...
              'The segment end time must be finite and greater than its start.');
    end
    solution = ode113(rhs, [start_time, final_time], initial, ode_options);
    if solution.x(end) ~= final_time
        error('coa:shooting:propagateSegment:IncompletePropagation', ...
              'Integration did not reach the requested segment end time.');
    end
end
