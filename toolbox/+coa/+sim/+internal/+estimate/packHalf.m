% Copyright (c) 2026 Andrew Binder

function half = packHalf(packed)
    % PACKHALF Drop the repeated half of a packed state and covariance.
    %   half = coa.sim.internal.estimate.packHalf(packed) takes the 342x1
    %   [x; P(:)] of coa.filter.packStateCovariance, P symmetric, and returns the
    %   189x1 [x; P(1,1); P(1,2); P(2,2); P(1,3); ...], P's upper triangle column
    %   by column. coa.sim.internal.estimate.unpackHalf is its inverse.
    half = zeros(189, 1);
    half(1:18) = packed(1:18);
    entry = 18;
    for column = 1:18
        for row = 1:column
            entry = entry + 1;
            half(entry) = packed(18 * column + row);
        end
    end
end
