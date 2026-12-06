% Copyright (c) 2026 Andrew Binder

function rows = bodyRows(body)
    % BODYROWS Rows of one body's [position; velocity] in the three-body state.
    %   rows = coa.util.bodyRows(body) returns the six rows, positions first,
    %   so state(rows) is the 6-element state of body 1, 2, or 3. The
    %   18-element state is [r1; r2; r3; v1; v2; v3].
    arguments
        body (1, 1) double {mustBeMember(body, [1, 2, 3])}
    end
    rows = [coa.util.positionRows(body), coa.util.velocityRows(body)];
end
