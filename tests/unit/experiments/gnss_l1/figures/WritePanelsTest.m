% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        WritePanelsTest < matlab.unittest.TestCase
    % Tests for gnssL1Support.figures.createPanel, writePanels and write
    % (experiments/gnss_l1): one file per panel, lettered in order, each
    % panel's figure closed once saved, and a .fig that opens visible.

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
