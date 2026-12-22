% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) FiguresTest < matlab.unittest.TestCase
    % Tests for the coa.figures experiment figure contract: checkModes,
    % writesFiles, create, finish (with style), outputFolder and palette.
    methods (TestMethodSetup)

        function closeFiguresAfterEachTest(tc)
            % Close every figure a test opens.
            watchFigures(tc);
        end

    end

    methods (Test)

        function checkModesAcceptsEveryMode(tc)
            % Each of the four modes passes, as a string or a char vector.
            modes = struct('a', "off", 'b', 'show', 'c', "save", 'd', 'both');
            keys = ["a", "b", "c", "d"];

            tc.verifyWarningFree(@() coa.figures.checkModes(modes, keys));
        end

        function checkModesNamesUnknownAndMissingKeys(tc)
            % A key the experiment lacks, or a plot left out, fails before the
            % run, and the message names both.
            modes = struct('kept', "show", 'typo', "off");

            tc.verifyError(@() coa.figures.checkModes(modes, ["kept", "missed"]), ...
                           'coa:figures:checkModes:PlotModeKeys');
            try
                coa.figures.checkModes(modes, {'kept'; 'missed'});
            catch problem
                tc.verifySubstring(problem.message, 'typo');
                tc.verifySubstring(problem.message, 'missed');
            end
        end

        function checkModesNamesTheInvalidPlot(tc)
            % A mistyped mode fails, and the message names its plot.
            modes = struct('good', "show", 'typo', "draw");

            keys = fieldnames(modes);

            tc.verifyError(@() coa.figures.checkModes(modes, keys), ...
                           'coa:figures:checkModes:InvalidMode');
            try
                coa.figures.checkModes(modes, keys);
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
            % "both" writes key.<format> for every format the options name,
            % creating the run folder, and leaves the figure open.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            options = plotOptions(fullfile(folder.Folder, "run"), "both");
            options.plot_formats = ["png", "pdf", "fig"];
            options.plot_resolution = 50;
            fig = coa.figures.create("both");
            plot(axes(fig), 1:3);

            coa.figures.finish(fig, options, 'plot');

            files = fullfile(options.output_folder, "plot." + options.plot_formats);
            tc.verifyTrue(all(arrayfun(@isfile, files)));
            tc.verifyTrue(isvalid(fig));
        end

        function finishClosesSavedFigure(tc)
            % "save" writes the default png, under the given name, and closes
            % the hidden figure.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            options = plotOptions(folder.Folder, "save");
            fig = coa.figures.create("save");

            coa.figures.finish(fig, options, 'plot', "name", "plot_detail");

            tc.verifyTrue(isfile(fullfile(folder.Folder, "plot_detail.png")));
            tc.verifyFalse(isvalid(fig));
        end

        function finishRejectsSettingsThatWriteNothing(tc)
            % A mistyped mode, or no formats in a mode that writes, would lose
            % the figure without a word; "show" needs no formats.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            fig = coa.figures.create("save");
            options = plotOptions(folder.Folder, "Save");
            tc.verifyError(@() coa.figures.finish(fig, options, 'plot'), ...
                           'coa:figures:checkModes:InvalidMode');

            for mode = ["save", "both"]
                options = plotOptions(folder.Folder, mode);
                options.plot_formats = strings(1, 0);
                tc.verifyError(@() coa.figures.finish(fig, options, 'plot'), ...
                               'coa:figures:finish:NoFormats');
            end
            tc.verifyTrue(isvalid(fig));
            options = plotOptions(folder.Folder, "show");
            options.plot_formats = strings(1, 0);
            tc.verifyWarningFree(@() coa.figures.finish(fig, options, 'plot'));
        end

        function finishStylesShownFigureWithoutSaving(tc)
            % "show" writes nothing and leaves the figure open, but still
            % applies the shared style.
            folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            options = plotOptions(folder.Folder, "show");
            fig = coa.figures.create("show");
            ax = axes(fig);

            coa.figures.finish(fig, options, 'plot');

            tc.verifyEmpty(dir(fullfile(folder.Folder, "*.png")));
            tc.verifyTrue(isvalid(fig));
            tc.verifyEqual(string(ax.FontName), "Arial");
            tc.verifyEqual(ax.FontSize, 9);
        end

        function outputFolderIsATimestampedRunFolder(tc)
            % Each run gets runs/<experiment>/<timestamp> at the repository
            % root, not yet created.
            folder = coa.figures.outputFolder("demo_experiment");
            [parent, timestamp] = fileparts(folder);
            [runs, experiment] = fileparts(parent);
            [~, runs_name] = fileparts(runs);

            tc.verifyEqual([runs_name, experiment], ["runs", "demo_experiment"]);
            tc.verifyNotEmpty(regexp(timestamp, '^\d{8}_\d{6}_\d{3}$', 'once'));
            tc.verifyFalse(isfolder(folder));
        end

        function paletteSeriesAreDistinctRgbRows(tc)
            % Three distinct categorical colors and a 256-step colormap.
            colors = coa.figures.palette();

            tc.verifySize(colors.series, [3, 3]);
            tc.verifySize(unique(colors.series, 'rows'), [3, 3]);
            tc.verifySize(colors.sequential, [256, 3]);
        end

    end
end

function options = plotOptions(output_folder, mode)
    % Options with one plot, 'plot', in mode, written to output_folder.
    options.plot_modes = struct('plot', mode);
    options.output_folder = output_folder;
end
