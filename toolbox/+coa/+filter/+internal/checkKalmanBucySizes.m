% Copyright (c) 2026 Andrew Binder

function checkKalmanBucySizes(state, covariance, jacobian, process_density, ...
                              measurement_jacobian, noise_density)
    % CHECKKALMANBUCYSIZES Size checks shared by the Kalman-Bucy functions.
    %   coa.filter.internal.checkKalmanBucySizes(state, covariance, F, W, H, R)
    %   errors with coa:filter:kalmanBucy:SizeMismatch unless P, F and W are
    %   n-by-n for the n-by-1 state, H is m-by-n and R is m-by-m.
    n = numel(state);
    m = size(measurement_jacobian, 1);
    square = @(matrix, k) isequal(size(matrix), [k, k]);
    if ~square(covariance, n) || ~square(jacobian, n) || ...
            ~square(process_density, n) || ...
            size(measurement_jacobian, 2) ~= n || ~square(noise_density, m)
        error('coa:filter:kalmanBucy:SizeMismatch', ...
              ['P, F and W must be %d-by-%d, H must be m-by-%d and R ' ...
               'm-by-m.'], n, n, n);
    end
end
