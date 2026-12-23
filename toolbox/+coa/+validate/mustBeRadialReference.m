% Copyright (c) 2026 Andrew Binder

function mustBeRadialReference(reference)
    % MUSTBERADIALREFERENCE Validate a spring-damper reference for the tether.
    %   coa.validate.mustBeRadialReference(reference) errors unless reference
    %   (as coa.tether.linearReference returns) has a positive length,
    %   nonnegative stiffness and damping, and a finite rate and acceleration.
    coa.validate.mustBeFiniteScalar(reference.length);
    mustBePositive(reference.length);
    coa.validate.mustBeFiniteScalar(reference.rate);
    coa.validate.mustBeFiniteScalar(reference.acceleration);
    coa.validate.mustBeFiniteScalar(reference.stiffness);
    mustBeNonnegative(reference.stiffness);
    coa.validate.mustBeFiniteScalar(reference.damping);
    mustBeNonnegative(reference.damping);
end
