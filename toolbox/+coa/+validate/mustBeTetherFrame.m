% Copyright (c) 2026 Andrew Binder

function mustBeTetherFrame(frame)
    % MUSTBETETHERFRAME Validate the frame scales the tether dynamics read.
    %   coa.validate.mustBeTetherFrame(frame) errors unless frame passes
    %   coa.validate.mustBeRadialFrame and frame.separation_accel, the second
    %   derivative of the Earth-Moon distance, is a finite scalar.
    coa.validate.mustBeRadialFrame(frame);
    coa.validate.mustBeFiniteScalar(frame.separation_accel);
end
