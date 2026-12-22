% Copyright (c) 2026 Andrew Binder

function existing = watchFigures(tc)
    % WATCHFIGURES Note the open figures and close any new ones at teardown.
    %   existing = watchFigures(tc) returns findall(groot, 'Type', 'figure')
    %   before a test draws, and registers a teardown on the test case tc
    %   that closes every figure opened since. newFigures(existing) lists
    %   those figures while the test runs.
    arguments
        tc (1, 1) matlab.unittest.TestCase
    end
    existing = findall(groot, 'Type', 'figure');
    tc.addTeardown(@() close(newFigures(existing)));
end
