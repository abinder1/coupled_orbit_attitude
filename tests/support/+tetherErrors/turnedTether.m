% Copyright (c) 2026 Andrew Binder

function relative = turnedTether(nominal, errors)
    % TURNEDTETHER Exact relative state after errors in tether coordinates.
    %   relative = tetherErrors.turnedTether(nominal, errors) moves nominal,
    %   the 6x1 relative state [p2 - p1; v2 - v1], by errors, 6x1: length,
    %   turn about two axes across the tether [rad], length rate, and
    %   direction rate along the same two axes, in axes that turn with the
    %   tether. The rotation is exact (eq:pf-curvature-exact), so tests of the
    %   second-order term do not share its expansion.
    len = norm(nominal(1:3));
    direction = nominal(1:3) / len;
    length_rate = direction' * nominal(4:6);
    direction_rate = (nominal(4:6) - length_rate * direction) / len;

    across = null(direction');
    turn = expm(coa.util.skew(across * errors(2:3)));
    turned_direction = turn * direction;
    turned_rate = turn * (direction_rate + across * errors(5:6));

    new_length = len + errors(1);
    relative = [new_length * turned_direction
                (length_rate + errors(4)) * turned_direction + ...
                new_length * turned_rate];
end
