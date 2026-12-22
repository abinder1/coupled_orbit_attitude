% Copyright (c) 2026 Andrew Binder

function mustBeFiniteScalar(value)
    % MUSTBEFINITESCALAR Validate a real, finite double scalar.
    %   coa.validate.mustBeFiniteScalar(value) errors unless value is one. It
    %   checks struct fields, which an arguments block cannot declare;
    %   integer types are rejected because they would round silently.
    mustBeA(value, 'double');
    mustBeScalarOrEmpty(value);
    mustBeNonempty(value);
    mustBeReal(value);
    mustBeFinite(value);
end
