% Copyright (c) 2026 Andrew Binder

function state = barycentricBodyState(id, relative, mu)
    % BARYCENTRICBODYSTATE Earth or Moon state from the Earth-to-Moon state.
    %   state = testInputs.barycentricBodyState(id, relative, mu) returns the
    %   6x1 barycentric [r; v] of the Earth (id 399) or the Moon (id 301).
    %   relative holds the Earth-to-Moon position and velocity in its first
    %   two columns (the ephemeris moon query); mu is the Moon's mass
    %   fraction, so the Earth sits at -mu and the Moon at 1 - mu times it.
    if id == 399
        weight = -mu;
    elseif id == 301
        weight = 1 - mu;
    else
        error('testInputs:barycentricBodyState:UnknownBody', ...
              'Unexpected body ID: %d.', id);
    end
    state = reshape(weight * relative(:, 1:2), 6, 1);
end
