% Copyright (c) 2026 Andrew Binder

function [derivative, jacobian] = threeBodyRates(state, eta, frame, reference, free)
    % THREEBODYRATES Rate of the three-body state and its Jacobian, unchecked.
    %   [derivative, jacobian] = coa.tether.internal.threeBodyRates(state, eta, ...
    %       frame, reference, free)
    % is coa.tether.threeBodyRhs, which documents the other inputs and the
    % outputs, for callers that run it at every ODE step. free(1:3) are the
    % bodies' free accelerations, already evaluated from any gravity model, as
    % coa.tether.internal.freeAccelerations returns them.
    %   Implements eq:pf-state-derivative, eq:pf-state-jacobian
    %   (docs/derivations/pulsating_filter.tex).
    [positions, velocities] = coa.util.splitState(state);
    relative = [positions(:, 2) - positions(:, 1); velocities(:, 2) - velocities(:, 1)];
    tether_accelerations = @coa.tether.internal.tetherAccelerations;
    if nargout > 1
        [tether, tether_dp, tether_du] = ...
            tether_accelerations(relative, eta, frame, reference, free);

        % d(positions)/dt is the velocities; the acceleration rows are
        % block-diagonal because body 3 does not see the tether.
        apart = zeros(6, 3);
        jacobian = [zeros(9), eye(9); ...
                    tether_dp, apart, tether_du, apart; ...
                    apart', free(3).da_dp, apart', free(3).da_dv];
    else
        tether = tether_accelerations(relative, eta, frame, reference, free);
    end

    % Accelerations follow the state order: tethered bodies 1-2, then body 3.
    derivative = [velocities(:); tether; free(3).acceleration];
end
