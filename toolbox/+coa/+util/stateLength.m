% Copyright (c) 2026 Andrew Binder

function count = stateLength()
    % STATELENGTH Number of elements in the three-body filter state.
    %   count = coa.util.stateLength() returns 18: the positions and
    %   velocities of three bodies, [r1; r2; r3; v1; v2; v3]
    %   (coa.util.positionRows, velocityRows). A packed [x; P(:)] filter
    %   vector has count + count^2 = 342 elements. arguments-block sizes
    %   stay literal, as MATLAB requires.
    count = 18;
end
