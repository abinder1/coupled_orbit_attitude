% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        EphemerisHaloDemoPlotsTest < matlab.unittest.TestCase
    % Tests of the ephemeris-halo experiments' logarithmic panels: two demos run
    % to the end, and plotContinuationStep draws a frame, each with its residual
    % and defect panels on a log y-axis (no derivation equation).
    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function haloCorrectionResidualsAreLogarithmic(tc)
            existing = watchFigures(tc);

            evalc('haloCorrectionDemo();');

            verifyLogPanel(tc, newFigures(existing), "Corrector residual history");
        end

        function referenceContinuityDefectsAreLogarithmic(tc)
            % The circular ephemeris stands in for DE440.
            demo = copyDemoBesideStubLoader(tc, "referenceContinuityDemo", ...
                                            "circularEphemerisInputs");
            addpath(fileparts(demo));
            existing = watchFigures(tc);

            evalc('referenceContinuityDemo("");');

            figures = newFigures(existing);
            verifyLogPanel(tc, figures, ...
                           "Reference continuity (zeros shown at floor)");
            verifyLogPanel(tc, figures, "Patch correction");
        end

        function continuationFrameDefectsAreLogarithmic(tc)
            % The frame's figure closes itself, so record its y-scales as it does.
            [parameters, options, patches] = haloInputs.padded(tc);
            scales = containers.Map();
            record = @(fig, ~) recordScalesAndDelete(fig, scales);
            tc.addTeardown(@set, groot, 'DefaultFigureCloseRequestFcn', 'remove');
            set(groot, 'DefaultFigureCloseRequestFcn', record);
            ephemerisHaloSupport.plots.plotContinuationStep(patches, patches, 0, 0, ...
                                                            options, parameters);
            panel = 'Patch position defects (display floor 10^{-9} m)';
            tc.verifyEqual(scales(panel), 'log');
        end

    end
end

function recordScalesAndDelete(fig, scales)
    % Close request that maps each panel title to its y-scale before deleting fig.
    for ax = findall(fig, 'Type', 'axes')'
        scales(ax.Title.String) = ax.YScale;
    end
    delete(fig);
end

function verifyLogPanel(tc, figures, panel_title)
    % Verify that the one panel with this title has a log y-axis.
    panels = findall(figures, 'Type', 'axes');
    titles = arrayfun(@(ax) string(ax.Title.String), panels);
    panel = panels(titles == panel_title);
    tc.assertNumElements(panel, 1);
    tc.verifyEqual(panel.YScale, 'log');
end
