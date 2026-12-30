% Copyright (c) 2026 Andrew Binder

function year_run = loadYear(folder)
    % LOADYEAR The twelve saved months of the GNSS year run, joined in order.
    %   year = gnssL1Support.loadYear(folder) reads the files gnssL1Year
    %   saves (data/gnss_l1/README.md, "Year run") and joins them along
    %   time. All twelve months must be there and made at one commit.
    %
    %   Args:
    %     folder: the run folder, runs/gnss_l1/year_2027.
    %
    %   Returns:
    %     year_run: struct with T samples over the year:
    %       epochs_et        1-by-T epochs, TDB seconds past J2000 [s]
    %       month            1-by-T calendar month of each sample, 1 to 12
    %       day_of_year      1-by-T day of each sample, 1 to 365 (UTC)
    %       covariance_m2    3-by-3-by-T fix covariance in rotating axes
    %                        [m^2], NaN where there is no fix
    %       has_fix          1-by-T logical
    %       satellite_count  1-by-T trackable satellites
    %       step_s           sample spacing [s]
    %       coa_revision     the commit that made the files
    %
    %   Raises:
    %     gnssL1:loadYear:MonthCount when the folder does not hold twelve
    %     month files; gnssL1:loadYear:MixedRevisions when they come from
    %     more than one commit; gnssL1:loadYear:MixedSteps when their
    %     sample spacings differ.
    arguments
        folder (1, 1) string {mustBeFolder}
    end

    MONTHS = 12;
    files = dir(fullfile(folder, '2027_*.mat'));
    if numel(files) ~= MONTHS
        error('gnssL1:loadYear:MonthCount', ...
              'Expected %d month files in %s, found %d.', MONTHS, folder, ...
              numel(files));
    end

    % dir lists 2027_01 to 2027_12 in name order, which is time order.
    parts = cell(1, MONTHS);
    for k = 1:MONTHS
        parts{k} = load(fullfile(files(k).folder, files(k).name), ...
                        'epochs_et', 'covariance_m2', 'has_fix', ...
                        'satellite_count', 'step_s', 'coa_revision');
        parts{k}.month = k * ones(size(parts{k}.epochs_et));
    end
    months = [parts{:}];

    revisions = unique(string({months.coa_revision}));
    if numel(revisions) ~= 1
        error('gnssL1:loadYear:MixedRevisions', ...
              'The month files come from %d commits: %s.', numel(revisions), ...
              strjoin(revisions, ', '));
    end

    steps = unique([months.step_s]);
    if numel(steps) ~= 1
        error('gnssL1:loadYear:MixedSteps', ...
              'The month files use %d sample spacings.', numel(steps));
    end

    year_run.epochs_et = [months.epochs_et];
    year_run.month = [months.month];
    % The run starts at 2027-01-01 00:00 UTC, so whole days past the first
    % epoch count the days of the year.
    SECONDS_PER_DAY = 86400;
    seconds_in = year_run.epochs_et - year_run.epochs_et(1);
    year_run.day_of_year = floor(seconds_in / SECONDS_PER_DAY) + 1;
    year_run.covariance_m2 = cat(3, months.covariance_m2);
    year_run.has_fix = [months.has_fix];
    year_run.satellite_count = [months.satellite_count];
    year_run.step_s = months(1).step_s;
    year_run.coa_revision = revisions;
end
