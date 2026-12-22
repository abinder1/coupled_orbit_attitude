% Copyright (c) 2026 Andrew Binder

function [revision, dirty] = repositoryState(folder)
    % REPOSITORYSTATE HEAD revision of a Git checkout and whether it has changes.
    %   [revision, dirty] = ephemerisHaloSupport.repositoryState(folder)
    %   returns the 40-character HEAD commit of the checkout at folder and
    %   true when `git status --porcelain` lists any uncommitted change.
    %   Errors with ephemerisHaloSupport:repositoryState:GitFailed if git fails.
    arguments
        folder {mustBeTextScalar}
    end
    % Both queries only read. safe.directory, given on the command line,
    % lets Windows git read a checkout owned by another user (a repo in WSL
    % opened from Windows MATLAB) for these two calls only.
    git = sprintf('git -c safe.directory=* -C "%s"', folder);
    [status, revision] = system([git, ' rev-parse HEAD']);
    revision = withoutCmdWarning(revision);
    if status ~= 0
        error('ephemerisHaloSupport:repositoryState:GitFailed', ...
              'Could not identify repository revision: %s', revision);
    end
    revision = strtrim(revision);

    [status, changes] = system([git, ' status --porcelain']);
    changes = withoutCmdWarning(changes);
    if status ~= 0
        error('ephemerisHaloSupport:repositoryState:GitFailed', ...
              'Could not inspect repository status: %s', changes);
    end
    dirty = ~isempty(strtrim(changes));
end

function text = withoutCmdWarning(text)
    % WITHOUTCMDWARNING Drop cmd.exe's UNC-folder warning from system() output.
    % On Windows, system() runs cmd.exe in MATLAB's current folder; when that
    % is a UNC path (e.g. \\wsl.localhost\...), cmd prints three lines first:
    % the quoted path, "CMD.EXE was started ...", and "UNC paths are not
    % supported ...". Left in, they become part of the revision and make
    % every checkout look dirty.
    lines = splitlines(string(text));
    notice = find(startsWith(lines, "CMD.EXE was started"), 1);
    if ~isempty(notice)
        lines(max(1, notice - 1):min(numel(lines), notice + 1)) = [];
    end
    text = char(strjoin(lines, newline));
end
