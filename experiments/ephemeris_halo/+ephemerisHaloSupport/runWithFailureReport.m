% Copyright (c) 2026 Andrew Binder

function runWithFailureReport(options)
    % RUNWITHFAILUREREPORT Run the perigee homotopy; on failure, save diagnostics.
    %   ephemerisHaloSupport.runWithFailureReport(options) runs
    %   runPerigeeHomotopy in a new options.output_folder (it refuses to
    %   overwrite a run) and, if it fails, writes failure.txt and a failure
    %   report there before rethrowing.
    expected_keys = fieldnames(ephemerisHaloSupport.homotopyOptions().plot_modes);
    coa.figures.checkModes(options.plot_modes, expected_keys);
    if isfolder(options.output_folder)
        error('ephemerisHaloSupport:runWithFailureReport:OutputExists', ...
              'Refusing to overwrite an existing run folder.');
    end
    [created, message] = mkdir(options.output_folder);
    if ~created
        error('ephemerisHaloSupport:runWithFailureReport:OutputFailed', '%s', message);
    end
    diary(fullfile(options.output_folder, 'console.log'));
    fprintf('Single-perigee run: %s\n', options.output_folder);
    try
        ephemerisHaloSupport.runPerigeeHomotopy(options);
    catch problem
        filename = fullfile(options.output_folder, 'failure.txt');
        [file, message] = fopen(filename, 'w');
        if file < 0
            fprintf(2, 'Could not write failure report: %s\n', message);
        else
            fprintf(file, '%s\n', getReport(problem, 'extended', 'hyperlinks', 'off'));
            fclose(file);
        end
        if ~isfile(fullfile(options.output_folder, 'report.md'))
            ephemerisHaloSupport.reports.writeFailureReport(problem, options);
        end
        fprintf(2, 'Run failed; partial outputs are in %s.\n', options.output_folder);
        diary off;
        rethrow(problem);
    end
    diary off;
end
