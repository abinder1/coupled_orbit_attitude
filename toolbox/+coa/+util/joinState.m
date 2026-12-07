% Copyright (c) 2026 Andrew Binder

function state = joinState(positions, velocities)
    % JOINSTATE Stack per-body positions and velocities into one state.
    %   state = coa.util.joinState(positions, velocities)
    % positions and velocities are 3xN, column k for body k; state is
    % [r1; ...; rN; v1; ...; vN]. coa.util.splitState is the inverse.
    arguments
        positions (3, :) double
        velocities (3, :) double
    end

    if size(positions, 2) ~= size(velocities, 2)
        error('coa:util:joinState:BodyCountMismatch', ...
              'positions and velocities must have the same number of bodies.');
    end

    % Column-major (:) stacks the bodies in order.
    state = [positions(:); velocities(:)];
end
