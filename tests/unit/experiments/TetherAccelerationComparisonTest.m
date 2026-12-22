% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        TetherAccelerationComparisonTest < matlab.unittest.TestCase
    % Smoke test of the script experiments/tether_filter/tetherAccelerationComparison
    % (no derivation equation).
    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function runsToTheEndWithoutDe440(tc)
            % The script reports and plots on a synthetic ephemeris. Its local
            % functions do not see its imports, so only running it shows that
            % every name they call resolves.
            script = copyDemoBesideStubLoader(tc, "tetherAccelerationComparison", ...
                                              "syntheticEphemerisInputs");
            existing = watchFigures(tc);

            printed = evalc('runScript(script)');

            tc.verifySubstring(printed, 'ephemeris - filter model');
            tc.verifySubstring(printed, 'Body 2 minus body 1');
            fig = newFigures(existing);
            tc.assertNumElements(fig, 1);

            % A signed and a magnitude panel for each of the five groups.
            tc.verifyNumElements(findall(fig, 'Type', 'axes'), 10);
        end

    end
end

function runScript(script)
    % Run the script in this workspace, which its clear command empties.
    run(script);
end
