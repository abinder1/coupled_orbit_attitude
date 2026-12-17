% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) SkewTest < matlab.unittest.TestCase
    % Tests for coa.util.skew (eq:skew)

    properties (TestParameter)
        v = {[1; 2; 3], [0; 0; 0], [-4.2; 0.1; 7]}
    end

    methods (Test)

        function matchesCrossProduct(tc, v)
            % skew(v)*w must equal cross(v, w) for a fixed w, including v = 0.
            w = [0.3; -1.1; 2.5];

            tc.verifyEqual(coa.util.skew(v) * w, cross(v, w), "AbsTol", 1e-12);
        end

        function isSkewSymmetric(tc, v)
            % skew(v)' must equal -skew(v) exactly, the defining skew-symmetry.
            S = coa.util.skew(v);

            tc.verifyEqual(S.', -S);
        end

    end
end
