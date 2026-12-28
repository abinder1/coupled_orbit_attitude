% Copyright (c) 2026 Andrew Binder

function [state, covariance] = unpackHalf(half)
    % UNPACKHALF State and full covariance of coa.sim.internal.estimate.packHalf.
    %   [state, covariance] = coa.sim.internal.estimate.unpackHalf(half) returns
    %   the 18x1 state and the symmetric 18x18 covariance of the 189x1 half.
    state = half(1:18);
    covariance = zeros(18);
    entry = 18;
    for column = 1:18
        for row = 1:column
            entry = entry + 1;
            covariance(row, column) = half(entry);
            covariance(column, row) = half(entry);
        end
    end
end
