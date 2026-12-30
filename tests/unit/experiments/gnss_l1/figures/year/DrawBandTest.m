% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        DrawBandTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.figures.year.drawBand (experiments/gnss_l1):
    % every median line stays above every band, and the line style is kept.

    properties
        panel   % axes of a print-size panel, closed after each test
        band    % 3-by-3 quantiles: low 1, middle 2, high 3 on each day
    end

    methods (TestMethodSetup)

        function makePanel(tc)
            % A fresh panel and a flat band for every test.
            tc.panel = gnssL1Support.figures.createPanel([8, 5]);
            tc.addTeardown(@close, ancestor(tc.panel, 'figure'));
            tc.band = [1 1 1; 2 2 2; 3 3 3];
        end

    end

    methods (Test)

        function linesStayAboveLaterBands(tc)
            % A second band must not cover the first band's line.
            gnssL1Support.figures.year.drawBand(tc.panel, tc.band, [0 0 1], "first");
            gnssL1Support.figures.year.drawBand(tc.panel, tc.band, [1 0 0], "second");
            % allchild, since the bands are hidden from Children (no legend
            % entry); children are listed top first: lines, then patches.
            types = string(get(allchild(tc.panel), 'Type'));
            tc.verifyEqual(types.', ["line", "line", "patch", "patch"]);
        end

        function lineStyleIsKept(tc)
            % A dashed median stays dashed; the default is solid.
            gnssL1Support.figures.year.drawBand(tc.panel, tc.band, [0 0 1], "solid");
            gnssL1Support.figures.year.drawBand(tc.panel, tc.band, [1 0 0], ...
                                                "dashed", 'LineStyle', "--");
            lines = findobj(tc.panel, 'Type', 'line');
            styles = containers.Map({lines.DisplayName}, {lines.LineStyle});
            tc.verifyEqual(styles('solid'), '-');
            tc.verifyEqual(styles('dashed'), '--');
        end

    end
end
