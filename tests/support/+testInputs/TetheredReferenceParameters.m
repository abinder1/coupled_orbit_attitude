% Copyright (c) 2026 Andrew Binder

classdef (Abstract) TetheredReferenceParameters < matlab.unittest.TestCase
    % TETHEREDREFERENCEPARAMETERS Parameters of the tethered reference tests.
    %   The two test classes of tetheredThreeBodyEkfPropagation inherit
    %   these sweeps: the mass fraction of body 2, the reference tether
    %   length rate (nondimensional) and the three-body state.

    properties (TestParameter)
        mass_2_fraction = {0.1, 0.5, 0.9}
        tether_length_rate = {0, 0.05, -0.2}
        state = testInputs.tetheredStates()
    end
end
