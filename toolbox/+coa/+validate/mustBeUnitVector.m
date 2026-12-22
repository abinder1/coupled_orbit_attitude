% Copyright (c) 2026 Andrew Binder

function mustBeUnitVector(value)
    % MUSTBEUNITVECTOR Validate a unit 2-norm, to rounding.
    %   coa.validate.mustBeUnitVector(value) errors unless norm(value) is 1.
    %   The tether functions use a direction as given, so any other length
    %   would scale the initial tether.
    ROUNDING = 1e-12;  % far above a normalized vector's few eps
    if ~(abs(norm(value) - 1) <= ROUNDING)
        error('coa:validate:mustBeUnitVector:NotUnit', ...
              'The direction must be a unit vector; its norm is %.15g.', ...
              norm(value));
    end
end
