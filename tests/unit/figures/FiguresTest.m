% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) FiguresTest < matlab.unittest.TestCase
    % Tests for the coa.figures plot-mode helpers: checkModes, writesFiles,
    % create and finish.
    methods (TestMethodSetup)

        function closeFiguresAfterEachTest(tc)
            % Close every figure a test opens.
            tc.addTeardown(@closeNewFigures, findall(groot, 'Type', 'figure'));
        end

    end

    methods (Test)

        function checkModesAcceptsEveryMode(tc)
            % Each of the four modes passes, as a string or a char vector.
            modes = struct('a', "off", 'b', 'show', 'c', "save", 'd', 'both');

            tc.verifyWarningFree(@() coa.figures.checkModes(modes));
        end

        function checkModesNamesTheInvalidPlot(tc)
            % A mistyped mode fails, and the message names its plot.
            modes = struct('good', "show", 'typo', "draw");

            tc.verifyError(@() coa.figures.checkModes(modes), ...
                           'coa:figures:checkModes:InvalidMode');
            try
                coa.figures.checkModes(modes);
            catch problem
                tc.verifySubstring(problem.message, 'typo');
            end
        end

        function onlySaveAndBothWriteFiles(tc)
            % Files are written in "save" and "both" modes only.
            tc.verifyEqual(arrayfun(@coa.figures.writesFiles, ...
                                    ["off", "show", "save", "both"]), ...
                           [false, false, true, true]);
        end

        function createHidesOnlySavedFigures(tc)
            % A "save" figure is drawn hidden; "show" and "both" are visible.
            hidden = coa.figures.create("save", 'Name', 'hidden');
            shown = coa.figures.create('show');
            both = coa.figures.create("both");

            tc.verifyEqual(string([hidden.Visible, shown.Visible, both.Visible]), ...
                           ["off", "on", "on"]);
            tc.verifyEqual(hidden.Name, 'hidden');
        end

        function finishWritesEachFormatAndKeepsBoth(tc)
            % "both" writes every file and leaves the figure open.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            files = fullfile(folder.Folder, ["plot.png", "plot.pdf", "plot.fig"]);
            fig = coa.figures.create("both");
            plot(axes(fig), 1:3);

            coa.figures.finish(fig, "both", files, "resolution", 50);

            tc.verifyTrue(all(arrayfun(@isfile, files)));
            tc.verifyTrue(isvalid(fig));
        end

        function finishClosesSavedFigure(tc)
            % "save" writes the file and closes the hidden figure.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(folder.Folder, "plot.png");
            fig = coa.figures.create("save");

            coa.figures.finish(fig, "save", file, "resolution", 50);

            tc.verifyTrue(isfile(file));
            tc.verifyFalse(isvalid(fig));
        end

        function finishLeavesShownFigureUnsaved(tc)
            % "show" writes nothing and leaves the figure open.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(folder.Folder, "plot.png");
            fig = coa.figures.create("show");

            coa.figures.finish(fig, "show", file);

            tc.verifyFalse(isfile(file));
            tc.verifyTrue(isvalid(fig));
        end

    end
end
