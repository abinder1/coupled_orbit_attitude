% Copyright (c) 2026 Andrew Binder

function [revision, dirty] = repositoryState(folder)
    % REPOSITORYSTATE HEAD revision of a Git checkout and whether it has changes.
    %   [revision, dirty] = ephemerisHaloSupport.repositoryState(folder)
    %   returns the 40-character HEAD commit of the checkout at folder and
    %   true when `git status` lists any uncommitted change.
    %   Errors with ephemerisHaloSupport:repositoryState:GitFailed if git fails.
    arguments
        folder {mustBeTextScalar}
    end
    % One query answers both, and starting git is most of its time. It only
    % reads. safe.directory, given on the command line, lets Windows git read
    % a checkout owned by another user (a repo in WSL opened from Windows
    % MATLAB) for this call only.
    command = sprintf(['git -c safe.directory=* -C "%s" status ' ...
                       '--porcelain=v2 --branch'], folder);
    [status, output] = system(command);
    output = withoutCmdWarning(output);
    if status ~= 0
        error('ephemerisHaloSupport:repositoryState:GitFailed', ...
              'Could not read the repository''s state: %s', output);
    end

    % Header lines start with "#"; every other line is an uncommitted change.
    lines = splitlines(string(strtrim(output)));
    is_header = startsWith(lines, "#");
    revision = char(extractAfter(lines(startsWith(lines, "# branch.oid ")), ...
                                 "# branch.oid "));
    if isempty(regexp(revision, '^[0-9a-f]{40}$', 'once'))
        error('ephemerisHaloSupport:repositoryState:GitFailed', ...
              'The repository has no commit yet.');
    end
    dirty = any(~is_header & strlength(lines) > 0);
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
