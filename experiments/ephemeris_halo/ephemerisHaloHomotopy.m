% Copyright (c) 2026 Andrew Binder

% Perigee-only Step 10; the eight-epoch sweep is deferred to Step 12.
clear;
clc;
close('all');

experiment_folder = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(experiment_folder));
addpath(experiment_folder, fullfile(root, 'toolbox'), ...
        fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
options = ephemerisHaloSupport.homotopyOptions();
if isfolder(options.output_folder)
    error('ephemerisHaloHomotopy:OutputExists', ...
          'Refusing to overwrite an existing run folder.');
end
[created, message] = mkdir(options.output_folder);
if ~created
    error('ephemerisHaloHomotopy:OutputFailed', '%s', message);
end
diary(fullfile(options.output_folder, 'console.log'));
fprintf('Step 10 single-perigee run: %s\n', options.output_folder);
try
    ephemerisHaloSupport.runPerigee(options);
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
        ephemerisHaloSupport.writeFailureReport(problem, options);
    end
    fprintf(2, 'Step 10 failed; partial outputs are in %s.\n', options.output_folder);
    diary off;
    rethrow(problem);
end
diary off;
