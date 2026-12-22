% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        SharedToolingTest < matlab.unittest.TestCase
    % Tests that miss_hit.cfg equals the emframe submodule's copy.
    % The MISS_HIT settings are shared with emframe (external/ephem_integrator);
    % edit both copies together.
    properties (Constant)
        shared_files = {'miss_hit.cfg'}
    end

    methods (Test)

        function matchesTheEmframeCopies(tc)
            % Each shared file must equal the emframe submodule's copy (line endings
            % normalized), so both repos lint the same way.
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

function text = readText(file_path)
    % Read a file with LF line endings, so CRLF checkouts compare equal.
    text = strrep(fileread(file_path), sprintf('\r\n'), newline);
end
