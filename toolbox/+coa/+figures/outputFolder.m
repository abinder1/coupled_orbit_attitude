% Copyright (c) 2026 Andrew Binder

function folder = outputFolder(experiment)
    % OUTPUTFOLDER A new run folder for an experiment's saved figures and data.
    %   folder = coa.figures.outputFolder(experiment) returns
    %   <repository root>/runs/<experiment>/<timestamp> as a string, with the
    %   timestamp yyyyMMdd_HHmmss_SSS (to the millisecond, so two runs started
    %   in the same second get their own folders). experiment is the
    %   experiment's folder under experiments/, e.g. "tether_filter". The
    %   folder is not created here: coa.figures.finish creates it when it
    %   first writes a file.
    arguments
        experiment (1, 1) string
    end

    % This file is toolbox/+coa/+figures/outputFolder.m: four levels up is
    % the repository root.
    root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
    timestamp = string(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS'));
    folder = string(fullfile(root, 'runs', experiment, timestamp));
end
