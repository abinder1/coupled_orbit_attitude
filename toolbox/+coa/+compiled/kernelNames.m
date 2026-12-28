% Copyright (c) 2026 Andrew Binder

function names = kernelNames()
    % KERNELNAMES Names of the integrations that can be compiled.
    %   names = coa.compiled.kernelNames() is a string row, one for each function
    %   of coa.compiled.kernel; coa.compiled.inputTypes knows the inputs of each.
    names = ["truthRate", "truthStates", "filterPass", "filterTrials", ...
             "reportingMaps", "homotopySegment", "pulsatingStates", ...
             "inertialStates", "keplerLeg", "keplerStates", "cr3bpStates", ...
             "embInertialStates"];
end
