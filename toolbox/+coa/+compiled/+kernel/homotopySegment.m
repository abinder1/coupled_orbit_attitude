% Copyright (c) 2026 Andrew Binder

function segment = homotopySegment(span, state, epsilon, parameters, tolerances)
    % HOMOTOPYSEGMENT A shooting segment's end state and its sensitivities.
    %   segment = coa.compiled.kernel.homotopySegment(span, state, epsilon, ...
    %       parameters, tolerances)
    % integrates coa.shooting.homotopyRhs with its variational equations from the
    % 6x1 pulsating state at span(1) to span(2). segment has fields final, the
    % 48x1 [x; Phi(:); dx/d_epsilon] there, and start_rate and final_rate, the
    % 6x1 state rates at the two ends. tolerances has fields relative and
    % absolute.
    %   Implements eq:hh-variational (docs/derivations/ephemeris_halo_homotopy.tex).
    options = odeset('RelTol', tolerances.relative, 'AbsTol', tolerances.absolute);
    rhs = @(time, augmented) augmentedRate(time, augmented, epsilon, parameters);
    initial = [state; reshape(eye(6), [], 1); zeros(6, 1)];
    ends = coa.compiled.sampleToEnd(rhs, span, initial, options);
    final = ends(:, end);
    segment.final = final;
    segment.start_rate = stateRate(span(1), state, epsilon, parameters);
    segment.final_rate = stateRate(span(2), final(1:6), epsilon, parameters);
end

function derivative = augmentedRate(time, augmented, epsilon, parameters)
    % d(Phi)/dt = A Phi and d(w)/dt = A w + df/d_epsilon, with A the state Jacobian.
    at_epoch = coa.frame.epochParameters(parameters, time);
    [flow, jacobian, d_depsilon] = ...
        coa.shooting.homotopyRhs(time, augmented(1:6), epsilon, at_epoch);
    stm = reshape(augmented(7:42), 6, 6);
    derivative = [flow; reshape(jacobian * stm, [], 1); ...
                  jacobian * augmented(43:48) + d_depsilon];
end

function derivative = stateRate(time, state, epsilon, parameters)
    % The state's own rate, without its partials.
    at_epoch = coa.frame.epochParameters(parameters, time);
    derivative = coa.shooting.homotopyRhs(time, state, epsilon, at_epoch);
end
