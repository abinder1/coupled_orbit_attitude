% Copyright (c) 2026 Andrew Binder

function names = initialSigmaFields()
    % INITIALSIGMAFIELDS Fields of the sigma struct tetherInitialCovariance needs.
    %   names = coa.filter.initialSigmaFields() returns the 1x6 string array
    %       "com_position"       center-of-mass position sigma
    %       "com_velocity"       center-of-mass velocity sigma
    %       "relative_position"  sigma of p2 - p1
    %       "relative_velocity"  sigma of v2 - v1
    %       "payload_position"   body 3 position sigma
    %       "payload_velocity"   body 3 velocity sigma
    %   Position fields end in "_position" and velocity fields in "_velocity",
    %   so callers converting units can select each kind by suffix.
    names = ["com_position", "com_velocity", "relative_position", ...
             "relative_velocity", "payload_position", "payload_velocity"];
end
