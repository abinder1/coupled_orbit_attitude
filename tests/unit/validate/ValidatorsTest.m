% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        ValidatorsTest < matlab.unittest.TestCase
    % Tests for the shared input checks in coa.validate

    methods (Test)

        function finiteScalarAcceptsOnlyRealFiniteDoubles(tc)
            % A finite double of either sign passes; every other value fails the
            % check that names its fault.
            check = @coa.validate.mustBeFiniteScalar;
            for value = [-2.5, 0, 1e6]
                tc.verifyWarningFree(@() check(value));
            end

            % Bad value, error id.
            invalid = {int32(1), 'MATLAB:validators:mustBeA'
                       "1", 'MATLAB:validators:mustBeA'
                       [1, 2], 'MATLAB:validators:mustBeScalarOrEmpty'
                       [], 'MATLAB:validators:mustBeNonempty'
                       1i, 'MATLAB:validators:mustBeReal'
                       NaN, 'MATLAB:validators:mustBeFinite'
                       Inf, 'MATLAB:validators:mustBeFinite'};
            for k = 1:size(invalid, 1)
                tc.verifyError(@() check(invalid{k, 1}), invalid{k, 2});
            end
        end

        function unitVectorAllowsOnlyRounding(tc)
            % Directions normalized in double precision pass; a norm off by 1e-9, a
            % zero vector and a NaN fail.
            check = @coa.validate.mustBeUnitVector;
            for phase = linspace(0, 2 * pi, 50)
                tc.verifyWarningFree(@() check([cos(phase); sin(phase); 0]));
            end
            for direction = {[1; 1; 0], [0; 0; 0], [1; NaN; 0], [1 + 1e-9; 0; 0]}
                tc.verifyError(@() check(direction{1}), ...
                               'coa:validate:mustBeUnitVector:NotUnit');
            end
        end

    end
end
