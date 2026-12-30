% Copyright (c) 2026 Andrew Binder

function elements = readElements(snapshot_folder)
    % READELEMENTS Read a saved snapshot of GNSS two-line element sets.
    %   elements = gnssL1Support.readElements(snapshot_folder) reads every
    %   <constellation>.tle file that fetchGnssElements wrote to
    %   snapshot_folder (three lines per satellite: name, line 1, line 2) and
    %   returns a struct with one entry per satellite along each field:
    %     name           n-by-1 string, the satellite name line
    %     constellation  n-by-1 string, the file's name (gps, glonass, ...)
    %     epoch_et       n-by-1 element epochs, TDB seconds past J2000
    %     sgp4           10-by-n element arrays in the units cspice_evsgp4
    %                    takes, as cspice_getelm returns them
    %   Needs Mice and a leapseconds kernel (gnssL1Support.loadSpice).
    %   Errors gnssL1:readElements:NoFiles when the folder holds no .tle file,
    %   and gnssL1:splitElementLines:NotElements when a file is not three
    %   lines per satellite.
    arguments
        snapshot_folder (1, 1) string
    end

    SGP4_ELEMENT_COUNT = 10;  % length of cspice_getelm's element array
    % Two-digit element years map to 2000-2099: every GNSS element set
    % fetched now has a 21st-century epoch.
    FIRST_YEAR = int32(2000);

    files = dir(fullfile(snapshot_folder, '*.tle'));
    if isempty(files)
        error('gnssL1:readElements:NoFiles', ...
              'No .tle files in %s.', snapshot_folder);
    end

    names = cell(numel(files), 1);
    constellations = cell(numel(files), 1);
    epochs = cell(numel(files), 1);
    sgp4 = cell(numel(files), 1);
    for f = 1:numel(files)
        [~, constellation] = fileparts(files(f).name);
        path = fullfile(files(f).folder, files(f).name);
        satellites = gnssL1Support.splitElementLines(fileread(path), path);

        % cspice_getelm takes the two element lines as rows of a char array.
        count = size(satellites, 1);
        names{f} = satellites(:, 1);
        constellations{f} = repmat(string(constellation), count, 1);
        epochs{f} = zeros(count, 1);
        sgp4{f} = zeros(SGP4_ELEMENT_COUNT, count);
        for s = 1:count
            element_lines = char(satellites(s, 2:3).');
            [epochs{f}(s), sgp4{f}(:, s)] = cspice_getelm(FIRST_YEAR, ...
                                                          element_lines);
        end
    end

    elements.name = vertcat(names{:});
    elements.constellation = vertcat(constellations{:});
    elements.epoch_et = vertcat(epochs{:});
    elements.sgp4 = [sgp4{:}];
end
