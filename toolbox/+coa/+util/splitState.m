% Copyright (c) 2026 Andrew Binder

function [positions, velocities] = splitState(state)
    % SPLITSTATE Split a [positions; velocities] state into per-body columns.
    %   [positions, velocities] = coa.util.splitState(state)
    % state is [r1; ...; rN; v1; ...; vN] for N bodies: the 18-element filter
    % state, the 12-element tether state [p1; p2; v1; v2] or a 6-element body
    % state. positions and velocities are 3xN, column k for body k.
    % coa.util.joinState is the inverse.
    arguments
        state (:, 1) double
    end

    count = numel(state) / 6;
    if count < 1 || count ~= fix(count)
        error('coa:util:splitState:InvalidLength', ...
              'state must hold 6 elements per body, not %d.', numel(state));
    end

    positions = reshape(state(1:3 * count), 3, count);
    velocities = reshape(state(3 * count + 1:end), 3, count);
end
