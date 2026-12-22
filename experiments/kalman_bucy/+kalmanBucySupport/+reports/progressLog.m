% Copyright (c) 2026 Andrew Binder

function progressLog(format, varargin)
    % PROGRESSLOG Print one timestamped progress line for kalmanBucyDemo.
    %   kalmanBucySupport.reports.progressLog(format, args...) prints
    %   "[HH:MM:SS +H:MM:SS] message", where the second stamp is the wall
    %   time since the first call (or since the last reset), then flushes
    %   so a log file redirected from matlab -batch follows the run.
    %   kalmanBucySupport.reports.progressLog() resets the elapsed-time origin.
    persistent start
    if nargin == 0 || isempty(start)
        start = tic;
        if nargin == 0
            return
        end
    end
    elapsed = seconds(toc(start));
    elapsed.Format = 'hh:mm:ss';
    message = sprintf(format, varargin{:});
    fprintf('[%s +%s] %s\n', char(datetime('now', 'Format', 'HH:mm:ss')), ...
            char(elapsed), message);
    drawnow('limitrate');
end
