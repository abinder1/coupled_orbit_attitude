% Copyright (c) 2026 Andrew Binder

function writeFailureReport(problem, options)
    % WRITEFAILUREREPORT Preserve an explicit incomplete-run report.
    %   ephemerisHaloSupport.reports.writeFailureReport(problem, options) records
    %   the error and any completed continuation attempts without implying
    %   that the required epsilon-one validation was performed.
    filename = fullfile(options.output_folder, 'report.md');
    [file, message] = fopen(filename, 'w');
    if file < 0
        error('ephemerisHaloSupport:reports:writeFailureReport:OpenFailed', ...
              '%s', message);
    end
    cleanup = onCleanup(@() fclose(file));
    fprintf(file, '# Single-epoch DE440 halo homotopy: incomplete\n\n');
    fprintf(file, '**The perigee run did not pass.** %s\n\n', problem.message);
    filename = fullfile(options.output_folder, 'continuation.mat');
    if isfile(filename)
        saved = load(filename, 'result', 'metadata');
        result = saved.result;
        fprintf(file, '- Last accepted epsilon: %.17g.\n', result.path(end).epsilon);
        fprintf(file, '- Accepted steps: %d; rejected/refined attempts: %d.\n', ...
                numel(result.path) - 1, sum(~result.log.accepted));
        fprintf(file, '- Attempt residual evaluations: %d.\n', ...
                sum(result.log.residual_evaluations));
        fprintf(file, '- Continuation reason: %s.\n', result.reason);
        fprintf(file, '- Perigee ET/TDB: %.9f s past J2000.\n', ...
                saved.metadata.perigee_et);
        fprintf(file, '- COA revision: `%s`; emframe revision: `%s`.\n\n', ...
                saved.metadata.coa_revision, saved.metadata.emframe_revision);
        fig = figure('Name', 'Incomplete continuation', 'Visible', 'off', 'Color', 'w');
        layout = tiledlayout(fig, 1, 2);
        ax = nexttile(layout);
        plot(ax, [result.path.epsilon], '.-');
        grid(ax, 'on');
        xlabel(ax, 'Accepted point');
        ylabel(ax, 'epsilon');
        ax = nexttile(layout);
        plot(ax, result.log.attempt, result.log.step, '.-');
        grid(ax, 'on');
        xlabel(ax, 'Attempt');
        ylabel(ax, 'Step');
        coa.figures.style(fig);
        exportgraphics(fig, fullfile(options.output_folder, 'partial-path.png'));
        close(fig);
        fprintf(file, '[Partial continuation plot](partial-path.png) and ');
        fprintf(file, '[saved attempts](continuation.mat).\n\n');
    end
    fprintf(file, ['Independent epsilon-one validation and the retained ', ...
                   'trajectory assessment were not completed. See ', ...
                   '[failure details](failure.txt) and ', ...
                   '[console transcript](console.log).\n']);
    clear cleanup;
end
