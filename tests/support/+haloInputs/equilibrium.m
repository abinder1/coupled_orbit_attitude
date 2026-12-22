% Copyright (c) 2026 Andrew Binder

function halo = equilibrium(mu)
    % EQUILIBRIUM Collinear point between the primaries, a trivially periodic halo.
    x = fzero(@(value) collinearAcceleration(value, mu), [0.7, 0.85]);
    halo = [x; 0; 0; 0; 0; 0];
end

function value = collinearAcceleration(x, mu)
    % x-acceleration of a resting particle on the x-axis, zero at a collinear point.
    acceleration = coa.orbit.cr3bp([x; 0; 0; 0; 0; 0], mu);
    value = acceleration(1);
end
