% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        WritePanelsTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.figures.createPanel, writePanels and write
    % (experiments/gnss_l1): one file per panel, lettered in order, each
    % panel's figure closed once saved, a .fig that opens visible with
    % automatic tick labels, aligned plot areas when asked, and linked
    % panels saved at their full height.

    properties
        folder  % temporary folder for the saved files, deleted after each test
    end

    methods (TestMethodSetup)

        function makeFolder(tc)
            % A fresh temporary folder for every test.
            import matlab.unittest.fixtures.TemporaryFolderFixture
            tc.folder = tc.applyFixture(TemporaryFolderFixture).Folder;
        end

    end

    methods (Test)

        function eachPanelGetsItsLetteredFiles(tc)
            % Two panels give base_a and base_b, each as PNG, PDF and FIG.
            panels = [gnssL1Support.figures.createPanel([8, 5]), ...
                      gnssL1Support.figures.createPanel([8, 5])];
            plot(panels(1), 1:3);
            plot(panels(2), 3:-1:1);
            gnssL1Support.figures.writePanels(panels, fullfile(tc.folder, "base"));
            for name = ["base_a.png", "base_a.pdf", "base_a.fig", ...
                        "base_b.png", "base_b.pdf", "base_b.fig"]
                tc.verifyTrue(isfile(fullfile(tc.folder, name)), name);
            end
            tc.verifyFalse(any(isvalid(panels)));
        end

        function savedFigOpensVisible(tc)
            % The .fig opens on screen, ready to edit by hand.
            panel = gnssL1Support.figures.createPanel([8, 5]);
            plot(panel, 1:3);
            gnssL1Support.figures.writePanels(panel, fullfile(tc.folder, "base"));
            reopened = openfig(fullfile(tc.folder, "base_a.fig"));
            tc.addTeardown(@close, reopened);
            tc.verifyEqual(char(reopened.Visible), 'on');
        end

        function savedFigKeepsAutomaticTickLabels(tc)
            % Minus signs go into the PNG and PDF only: the .fig's negative
            % tick labels still follow its limits when edited by hand.
            panel = gnssL1Support.figures.createPanel([8, 5]);
            plot(panel, -3:3);
            gnssL1Support.figures.writePanels(panel, fullfile(tc.folder, "base"));
            reopened = openfig(fullfile(tc.folder, "base_a.fig"));
            tc.addTeardown(@close, reopened);
            reopened_axes = findall(reopened, 'Type', 'axes');
            tc.verifyEqual(char(reopened_axes.YAxis.TickLabelsMode), 'auto');
            tc.verifyTrue(any(startsWith(string(reopened_axes.YAxis.TickLabels), "-")));
        end

        function alignedPanelsShareOnePlotArea(tc)
            % A two-line y label pushes only its own plot area right unless
            % the panels are aligned: then both start and end together.
            panels = [gnssL1Support.figures.createPanel([16, 5]), ...
                      gnssL1Support.figures.createPanel([16, 5])];
            plot(panels(1), 1:3);
            plot(panels(2), [1e5, 3e5]);
            ylabel(panels(1), 'One line');
            ylabel(panels(2), {'Two', 'lines'});
            gnssL1Support.figures.writePanels(panels, fullfile(tc.folder, "base"), ...
                                              'AlignPlotAreas', true);
            inner_cm = zeros(2, 4);
            for k = 1:2
                name = "base_" + char('a' + k - 1) + ".fig";
                reopened = openfig(fullfile(tc.folder, name));
                tc.addTeardown(@close, reopened);
                reopened_axes = findall(reopened, 'Type', 'axes');
                reopened_axes.Units = 'centimeters';
                inner_cm(k, :) = reopened_axes.InnerPosition;
            end
            tc.verifyEqual(inner_cm(1, [1 3]), inner_cm(2, [1 3]), 'AbsTol', 1e-6);
        end

        function linkedPanelsKeepTheirHeight(tc)
            % Linked axes once made a hidden figure grow a toolbar after
            % its first export, saving the next file about 1.3 cm short:
            % every file of a linked stack has its panel's full height.
            HEIGHTS_CM = [7.5, 6];
            CM_PER_INCH = 2.54;
            PNG_DPI = 300;
            panels = [gnssL1Support.figures.createPanel([16, HEIGHTS_CM(1)]), ...
                      gnssL1Support.figures.createPanel([16, HEIGHTS_CM(2)])];
            plot(panels(1), 1:3);
            plot(panels(2), 3:-1:1);
            linkaxes(panels, 'x');
            gnssL1Support.figures.writePanels(panels, fullfile(tc.folder, "base"), ...
                                              'AlignPlotAreas', true);
            for k = 1:2
                name = "base_" + char('a' + k - 1) + ".png";
                height_px = imfinfo(fullfile(tc.folder, name)).Height;
                height_cm = height_px / PNG_DPI * CM_PER_INCH;
                tc.verifyEqual(height_cm, HEIGHTS_CM(k), 'AbsTol', 0.05, name);
            end
        end

        function panelFigureHasThePrintSize(tc)
            % The figure is the size asked for, in the AIAA typeface.
            panel = gnssL1Support.figures.createPanel([8.1, 6]);
            figure_handle = ancestor(panel, 'figure');
            tc.addTeardown(@close, figure_handle);
            figure_handle.Units = 'centimeters';
            tc.verifyEqual(figure_handle.Position(3:4), [8.1, 6], 'AbsTol', 0.05);
            tc.verifyEqual(panel.FontName, gnssL1Support.figures.style().font_name);
        end

    end
end
