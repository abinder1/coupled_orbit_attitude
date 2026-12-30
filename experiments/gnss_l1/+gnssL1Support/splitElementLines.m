% Copyright (c) 2026 Andrew Binder

function satellites = splitElementLines(text, source)
    % SPLITELEMENTLINES Split three-line element text into checked lines.
    %   satellites = gnssL1Support.splitElementLines(text, source) splits text
    %   (a CelesTrak reply or a saved .tle file), where each satellite takes
    %   three lines, into an n-by-3 string array: one row per satellite, with
    %   its name, element line 1 and element line 2. Trailing spaces are
    %   removed and blank lines dropped. source names the text in the error
    %   message.
    %
    %   Errors gnssL1:splitElementLines:NotElements when the line count is not
    %   a multiple of three or a satellite's second and third lines do not
    %   start with "1 " and "2 ".
    arguments
        text (1, 1) string
        source (1, 1) string
    end

    LINES_PER_SATELLITE = 3;
    ERROR_PREVIEW_CHARS = 200;  % enough to show a short service message

    lines = strip(splitlines(text), 'right');
    lines = lines(strlength(lines) > 0);

    % Check the shape before anyone parses it: a service error page or a
    % truncated file must not pass as element sets.
    count_ok = ~isempty(lines) && mod(numel(lines), LINES_PER_SATELLITE) == 0;
    if count_ok
        line_1 = lines(2:LINES_PER_SATELLITE:end);
        line_2 = lines(3:LINES_PER_SATELLITE:end);
        count_ok = all(startsWith(line_1, "1 ")) && all(startsWith(line_2, "2 "));
    end
    if ~count_ok
        preview = char(text);
        error('gnssL1:splitElementLines:NotElements', ...
              '%s is not three-line element sets:\n%s', ...
              source, preview(1:min(ERROR_PREVIEW_CHARS, end)));
    end
    satellites = reshape(lines, LINES_PER_SATELLITE, []).';
end
