% Copyright (c) 2026 Andrew Binder

function rows = positionRows(body)
    % POSITIONROWS Rows of the 18-element three-body state holding positions.
    %   rows = coa.util.positionRows() returns 1:9, the positions of bodies
    %   1-3. rows = coa.util.positionRows(body) returns the three rows of one
    %   body. The state is [r1; r2; r3; v1; v2; v3].
    arguments
        body (1, 1) double {mustBeMember(body, [1, 2, 3])} = 1
    end

    % The default body = 1 is unused when no argument is given.
    if nargin == 0
        rows = 1:9;
    else
        rows = 3 * body - 2:3 * body;
    end
end
