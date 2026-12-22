% Copyright (c) 2026 Andrew Binder

function [to_relative, to_bodies] = relativeMaps(eta)
    % RELATIVEMAPS Between an 18x1 state and the pair's relative state.
    %   to_relative (6x18) gives [p2 - p1; v2 - v1]. to_bodies (18x6) puts
    %   bodies 1 and 2 at -eta and 1 - eta of a relative state, with the
    %   pair's center of mass and body 3 at 0 (eq:pf-curvature-split).
    to_relative = kron(eye(2), kron([-1, 1, 0], eye(3)));
    to_bodies = kron(eye(2), kron([-eta; 1 - eta; 0], eye(3)));
end
