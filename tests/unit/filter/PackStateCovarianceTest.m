% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PackStateCovarianceTest < matlab.unittest.TestCase
    % Tests for coa.filter.packStateCovariance and unpackStateCovariance.
    methods (Test)

        function roundTripsAndSymmetrizes(tc)
            % An 18-state and asymmetric 18x18 matrix pack into 342 values; unpacking
            % returns the state exactly and the symmetric part of the matrix.
            state = sin(1:18)';
            covariance = reshape(cos(1:324), 18, 18);
            packed = coa.filter.packStateCovariance(state, covariance);

            tc.verifySize(packed, [342, 1]);
            [unpacked_state, unpacked_covariance] = ...
                coa.filter.unpackStateCovariance(packed);
            tc.verifyEqual(unpacked_state, state);
            tc.verifyEqual(unpacked_covariance, (covariance + covariance') / 2);
        end

    end
end
