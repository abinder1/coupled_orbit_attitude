% Copyright (c) 2026 Andrew Binder

function rows = velocityRows(body)
    % VELOCITYROWS Rows of the 18-element three-body state holding velocities.
    %   rows = coa.util.velocityRows() returns 10:18, the velocities of bodies
    %   1-3. rows = coa.util.velocityRows(body) returns the three rows of one
    %   body. The state is [r1; r2; r3; v1; v2; v3].
    arguments
        body (1, 1) double {mustBeMember(body, [1, 2, 3])} = 1
    end

    % The default body = 1 is unused when no argument is given.
    if nargin == 0
        rows = 10:18;
    else
        rows = 9 + (3 * body - 2:3 * body);
    end
end
