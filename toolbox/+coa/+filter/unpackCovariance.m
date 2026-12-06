% Copyright (c) 2026 Andrew Binder

function covariance = unpackCovariance(packed_covariance)
    % UNPACKCOVARIANCE Reshape a packed covariance and symmetrize it.
    covariance = reshape(packed_covariance, [18, 18]);
    covariance = (covariance + covariance') / 2;
end
