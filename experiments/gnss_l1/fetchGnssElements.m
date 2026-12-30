% Copyright (c) 2026 Andrew Binder

function snapshot_folder = fetchGnssElements()
    % FETCHGNSSELEMENTS Save today's CelesTrak GNSS element sets as a snapshot.
    %   snapshot_folder = fetchGnssElements() downloads the current two-line
    %   element sets of the four global constellations from CelesTrak's GP
    %   service and writes them, with trailing spaces removed, to
    %   data/gnss_l1/celestrak_<YYYYMMDD>/<constellation>.tle, with the UTC
    %   retrieval time in retrieved_utc.txt beside them. data/gnss_l1/README.md
    %   says which groups these are and how the snapshot is used.
    %
    %   Errors gnssL1:fetchGnssElements:SnapshotExists when today's folder is
    %   already there (a snapshot is never overwritten), and
    %   gnssL1:elements:splitLines:NotElements when a download is not three
    %   lines per satellite, and gnssL1:fetchGnssElements:TooLarge when one is
    %   far larger than any constellation's element sets.

    % CelesTrak group of each constellation's operational satellites.
    GROUPS = struct('gps', "gps-ops", 'glonass', "glo-ops", ...
                    'galileo', "galileo", 'beidou', "beidou");
    GP_URL = "https://celestrak.org/NORAD/elements/gp.php";
    FETCH_TIMEOUT_S = 30;
    % A group is about 10 kB; a reply 100 times that is not element sets.
    MAX_REPLY_CHARS = 1e6;
    fetch_options = weboptions('Timeout', FETCH_TIMEOUT_S, 'ContentType', 'text');

    % One dated folder per retrieval.
    retrieved = datetime('now', 'TimeZone', 'UTC');
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    snapshot_folder = fullfile(root, 'data', 'gnss_l1', ...
                               "celestrak_" + string(retrieved, 'yyyyMMdd'));
    if isfolder(snapshot_folder)
        error('gnssL1:fetchGnssElements:SnapshotExists', ...
              '%s exists already; snapshots are never overwritten.', ...
              snapshot_folder);
    end

    % Download every group before writing anything, so a failed download
    % leaves no partial snapshot.
    constellations = string(fieldnames(GROUPS))';
    replies = cell(size(constellations));
    for k = 1:numel(constellations)
        group = GROUPS.(constellations(k));
        source = "CelesTrak group " + group;
        reply = string(webread(GP_URL, 'GROUP', group, 'FORMAT', 'tle', ...
                               fetch_options));
        if strlength(reply) > MAX_REPLY_CHARS
            error('gnssL1:fetchGnssElements:TooLarge', ...
                  '%s sent %d characters, more than %d.', ...
                  source, strlength(reply), MAX_REPLY_CHARS);
        end
        replies{k} = gnssL1Support.elements.splitLines(reply, source);
    end

    mkdir(snapshot_folder);
    for k = 1:numel(constellations)
        writelines(reshape(replies{k}.', [], 1), ...
                   fullfile(snapshot_folder, constellations(k) + ".tle"), ...
                   'LineEnding', '\n');
    end
    writelines(string(retrieved, 'yyyy-MM-dd''T''HH:mm:ss''Z'''), ...
               fullfile(snapshot_folder, 'retrieved_utc.txt'), 'LineEnding', '\n');
end
