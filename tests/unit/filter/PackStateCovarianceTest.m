% Copyright (c) 2026 Andrew Binder

classdef PackStateCovarianceTest < matlab.unittest.TestCase
    % Tests for coa.filter.packStateCovariance and unpackStateCovariance.
    methods (Test)

        function roundTripsAndSymmetrizes(tc)
            % Check that packing round-trips and unpacking symmetrizes.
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
