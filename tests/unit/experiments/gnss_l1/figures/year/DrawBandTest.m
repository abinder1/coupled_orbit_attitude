% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        DrawBandTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.figures.year.drawBand (experiments/gnss_l1):
    % every median line stays above every band, and the line style is kept.

    methods (Test)

        function linesStayAboveLaterBands(tc)
            % A second band must not cover the first band's line.
            panel = gnssL1Support.figures.createPanel([8, 5]);
            tc.addTeardown(@close, ancestor(panel, 'figure'));
            band = [1 1 1; 2 2 2; 3 3 3];
            gnssL1Support.figures.year.drawBand(panel, band, [0 0 1], "first");
            gnssL1Support.figures.year.drawBand(panel, band, [1 0 0], "second");
            % allchild, since the bands are hidden from Children (no legend
            % entry); children are listed top first: lines, then patches.
            types = string(get(allchild(panel), 'Type'));
            tc.verifyEqual(types.', ["line", "line", "patch", "patch"]);
        end

        function lineStyleIsKept(tc)
            % A dashed median stays dashed; the default is solid.
            panel = gnssL1Support.figures.createPanel([8, 5]);
            tc.addTeardown(@close, ancestor(panel, 'figure'));
            band = [1 1 1; 2 2 2; 3 3 3];
            gnssL1Support.figures.year.drawBand(panel, band, [0 0 1], "solid");
            gnssL1Support.figures.year.drawBand(panel, band, [1 0 0], "dashed", ...
                                                'LineStyle', "--");
            lines = findobj(panel, 'Type', 'line');
            styles = containers.Map({lines.DisplayName}, {lines.LineStyle});
            tc.verifyEqual(styles('solid'), '-');
            tc.verifyEqual(styles('dashed'), '--');
        end

    end
end
