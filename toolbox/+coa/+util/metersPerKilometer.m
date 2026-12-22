% Copyright (c) 2026 Andrew Binder

function count = metersPerKilometer()
    % METERSPERKILOMETER Meters in one kilometer, for km <-> m conversions.
    %   count = coa.util.metersPerKilometer() returns 1000. Scenario lengths
    %   are in km while sensor accuracies, sigmas and reported speeds are in
    %   m or m/s; every such conversion reads the factor from here.
    count = 1000;
end
