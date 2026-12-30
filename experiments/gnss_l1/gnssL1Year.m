% Copyright (c) 2026 Andrew Binder
%
% GNSSL1YEAR GNSS fix covariance at Earth-Moon L1 for all of 2027.
%   Simulates each calendar month of 2027 at 5 min steps
%   (gnssL1Support.simulateWindow), builds the 3x3 fix covariance in the
%   rotating axes at each sample (gnssL1Support.link.positionCovariance),
%   and saves one file per month to runs/gnss_l1/year_2027/2027_MM.mat.
%   runs/ is not in git: each file is about 1.2 MB, past the repository's
%   500 KB limit, and the files name the commit that rebuilds them.
%   A month already saved is skipped, so a stopped run picks up where it
%   left off; delete the folder to start over. data/gnss_l1/README.md,
%   "Year run", lists the saved fields.
%   Needs EMFRAME_DE440_*, EMFRAME_MICE_ROOT, EMFRAME_LSK and
%   GNSS_PATTERNS_ROOT in the local config.

config_path = coa.sim.ephemerisConfigPath();
gnssL1Support.elements.loadSpice(config_path);
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
out_folder = fullfile(root, 'runs', 'gnss_l1', 'year_2027');
if ~isfolder(out_folder)
    mkdir(out_folder);
end

% The saved files name the commit they came from, so the code must be
% committed first.
addpath(fullfile(root, 'experiments', 'ephemeris_halo'));
[revision, dirty] = ephemerisHaloSupport.repositoryState(root);
if dirty
    error('gnssL1Year:Uncommitted', ...
          'Commit or stash every change first: the results name the commit.');
end

YEAR = 2027;
STEP_S = 300;

for month = 1:12
    out_file = fullfile(out_folder, sprintf('%d_%02d.mat', YEAR, month));
    if isfile(out_file)
        fprintf('%d-%02d already saved, skipped.\n', YEAR, month);
        continue
    end

    % One calendar month, its last sample one step before the next month.
    % Its length comes from the UTC calendar (2027 has no leap second), not
    % as a difference of two ET values: ET is TDB, which drifts against UTC
    % by up to about 1.7 ms over a year, so that difference is a fraction of
    % a millisecond off a whole number of steps.
    start_et = cspice_str2et(sprintf('%d-%02d-01T00:00:00', YEAR, month));
    first_day = datetime(YEAR, month, 1);
    month_s = seconds((first_day + calmonths(1)) - first_day);
    timer = tic;
    window = gnssL1Support.simulateWindow(start_et, month_s, STEP_S, ...
                                          config_path);
    fix = gnssL1Support.link.positionCovariance(window.receiver, ...
                                                window.satellites_km, ...
                                                window.visibility.is_trackable);

    % What one month saves (data/gnss_l1/README.md, "Year run").
    result = struct();
    result.epochs_et = window.epochs_et;
    result.covariance_m2 = fix.covariance_m2;
    result.satellite_count = fix.satellite_count.';
    result.has_fix = squeeze(~isnan(fix.covariance_m2(1, 1, :))).';
    result.cn0_centi_dbhz = gnssL1Support.storedCn0(window.visibility.cn0_dbhz);
    result.is_trackable = window.visibility.is_trackable;
    result.satellite_names = window.elements.name;
    result.transmitter_types = window.types;
    result.step_s = STEP_S;
    result.element_snapshot = window.element_snapshot;
    result.coa_revision = revision;
    save(out_file, '-struct', 'result', '-v7');
    fprintf('%d-%02d: %d samples, fix in %.1f%%, %.0f s.\n', YEAR, month, ...
            numel(result.epochs_et), 100 * mean(result.has_fix), toc(timer));
end
