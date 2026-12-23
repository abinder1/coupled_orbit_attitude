% Copyright (c) 2026 Andrew Binder

function free = freeAccelerations(time, bodies, accel_fn, with_jacobians)
    % FREEACCELERATIONS Free acceleration of each body, checked.
    %   free = coa.tether.internal.freeAccelerations(time, bodies, accel_fn, ...
    %       with_jacobians)
    % bodies is 6xN, one state [rho; v] per column, and accel_fn is as in
    % coa.tether.pulsatingTetherAccel. free is a 1xN struct array with field
    % acceleration (3x1) and, when with_jacobians is true, da_dp and da_dv
    % (3x3), its partials with respect to rho and v. Errors unless every value
    % accel_fn returns is real, finite and of that size.
    for body = size(bodies, 2):-1:1
        label = sprintf('body %d free ', body);
        if with_jacobians
            [acceleration, da_dp, da_dv] = accel_fn(time, bodies(:, body));
            mustBeFiniteOfSize(da_dp, [3, 3], [label, 'position Jacobian']);
            mustBeFiniteOfSize(da_dv, [3, 3], [label, 'velocity Jacobian']);
            free(body).da_dp = da_dp;
            free(body).da_dv = da_dv;
        else
            acceleration = accel_fn(time, bodies(:, body));
        end
        mustBeFiniteOfSize(acceleration, [3, 1], [label, 'acceleration']);
        free(body).acceleration = acceleration;
    end
end

function mustBeFiniteOfSize(value, expected_size, label)
    % A real, finite double array of the expected size; label names it.
    validateattributes(value, {'double'}, {'real', 'finite', 'size', expected_size}, ...
                       mfilename, label);
end
