% Copyright (c) 2026 Andrew Binder

classdef SharedToolingTest < matlab.unittest.TestCase
    % The test report script and MISS_HIT settings are shared with the
    % emframe submodule (external/ephem_integrator); edit both copies together.
    properties (Constant)
        shared_files = {fullfile('scripts', 'test_report.py'), 'miss_hit.cfg'}
    end

    methods (Test)

        function matchesTheEmframeCopies(tc)
            % Check that the shared tooling matches emframe's copies.
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            emframe_root = fullfile(root, 'external', 'ephem_integrator');

            for k = 1:numel(tc.shared_files)
                name = tc.shared_files{k};

                tc.verifyEqual(readText(fullfile(root, name)), ...
                               readText(fullfile(emframe_root, name)), name);
            end
        end

    end
end

function text = readText(path)
    % Read a file with LF line endings, so CRLF checkouts compare equal.
    text = strrep(fileread(path), sprintf('\r\n'), newline);
end
