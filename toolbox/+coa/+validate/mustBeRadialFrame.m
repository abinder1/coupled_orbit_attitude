% Copyright (c) 2026 Andrew Binder

function mustBeRadialFrame(frame)
    % MUSTBERADIALFRAME Validate the frame scales the tether's radial law reads.
    %   coa.validate.mustBeRadialFrame(frame) errors unless frame.separation,
    %   the Earth-Moon distance, is a finite positive scalar and
    %   frame.separation_rate a finite one of either sign.
    coa.validate.mustBeFiniteScalar(frame.separation);
    mustBePositive(frame.separation);
    coa.validate.mustBeFiniteScalar(frame.separation_rate);
end
