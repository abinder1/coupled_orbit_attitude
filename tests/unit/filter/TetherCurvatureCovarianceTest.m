% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        TetherCurvatureCovarianceTest < matlab.unittest.TestCase
    % Tests for coa.filter.tetherCurvatureCovariance (eq:pf-curvature-moment,
    % eq:pf-curvature-split, eq:pf-curvature-displacement,
    % eq:pf-tether-coordinate-errors)

    properties (Constant)
        % Any draw must pass; the seed is fixed only so a failure repeats.
        seed = 7
        eta = 0.3
        % A tilted tether (length 0.7) that turns and lengthens.
        relative = [0.6; -0.2; 0.3; 0.5; 1.1; -0.4]
        % A few products of 6x6 and 18x18 matrices.
        rounding = 100 * eps
    end

    methods (Test)

        function matchesSampledExactDisplacement(tc)
            % The closed form must equal the second moment of the exact displacement
            % minus its linear part, sampled with all six errors correlated.
            stream = RandStream("mt19937ar", "Seed", tc.seed);
            SAMPLES = 20000;
            % Errors of about 1e-3 make the third order 1e-3 of the second,
            % well under the sampling error of about 1 / sqrt(SAMPLES).
            factor = 1e-3 * (eye(6) + 0.5 * randn(stream, 6));
            exact = @(errors) tetherErrors.turnedTether(tc.relative, errors);
            % Truncation is about STEP^2 = 1e-10, far under the errors' 1e-3.
            STEP = 1e-5;
            jacobian = centralDifferenceJacobian(exact, zeros(6, 1), "step", STEP);

            products = zeros(6, 6, SAMPLES);
            for k = 1:SAMPLES
                errors = factor * randn(stream, 6, 1);
                bend = exact(errors) - tc.relative - jacobian * errors;
                products(:, :, k) = bend * bend';
            end
            sampled = mean(products, 3);
            standard_error = std(products, 0, 3) / sqrt(SAMPLES);

            linear_factor = jacobian * factor;
            relative_covariance = linear_factor * linear_factor';
            moment = relativeMoment(tc.relative, relative_covariance, tc.eta);

            % Five standard errors: a false alarm in 36 entries is about 2e-5.
            tc.verifyLessThan(abs(moment - sampled) ./ standard_error, 5);
        end

        function sidewaysErrorGivesTheHandWorkedBend(tc)
            % A tether at rest with one uncertain sideways direction has only the
            % radial entry 3 * sigma^4 / (4 * length^2).
            len = 2;
            sigma = 0.01;
            relative_covariance = zeros(6);
            relative_covariance(2, 2) = sigma^2;
            moment = relativeMoment([len; 0; 0; 0; 0; 0], relative_covariance, tc.eta);

            expected = zeros(6);
            expected(1, 1) = 3 * sigma^4 / (4 * len^2);
            tc.verifyEqual(moment, expected, ...
                           "AbsTol", tc.rounding * expected(1, 1));
        end

        function lengthErrorsAddNothing(tc)
            % Errors of the length and its rate alone keep the tether on its line, where
            % the Cartesian covariance is exact.
            len = norm(tc.relative(1:3));
            direction = tc.relative(1:3) / len;
            transverse = eye(3) - direction * direction';
            direction_rate = transverse * tc.relative(4:6) / len;
            factor = 1e-3 * [direction, zeros(3, 1); direction_rate, direction];
            moment = relativeMoment(tc.relative, factor * factor', tc.eta);

            % An error of the same size in every direction sets the scale.
            scale = norm(relativeMoment(tc.relative, 1e-6 * eye(6), tc.eta));
            tc.verifyLessThan(norm(moment), tc.rounding * scale);
        end

        function growsWithTheSquareOfTheCovariance(tc)
            % Quadrupling the covariance (twice the sigmas) gives 16 times the term.
            [state, covariance] = correlatedPair(tc);
            term = @(P) coa.filter.tetherCurvatureCovariance(state, P, tc.eta);
            tc.verifyEqual(term(4 * covariance), 16 * term(covariance), ...
                           "AbsTol", tc.rounding * norm(16 * term(covariance)));
        end

        function isACovarianceOfTheRelativeStateOnly(tc)
            % The term must be symmetric and positive semidefinite, and must give the
            % center of mass and body 3 nothing.
            [state, covariance] = correlatedPair(tc);
            addition = coa.filter.tetherCurvatureCovariance(state, covariance, tc.eta);
            scale = norm(addition);

            tc.verifyGreaterThan(scale, 0);
            tc.verifyEqual(addition, addition');
            tc.verifyGreaterThan(min(eig(addition)), -tc.rounding * scale);
            to_com = kron(eye(2), kron([1 - tc.eta, tc.eta, 0], eye(3)));
            tc.verifyLessThan(norm(to_com * addition), tc.rounding * scale);
            tc.verifyEqual(addition(coa.util.bodyRows(3), :), zeros(6, 18));
        end

    end
end

function moment = relativeMoment(relative, relative_covariance, eta)
    % The term's 6x6 part in [p2 - p1; v2 - v1], for a pair whose center of
    % mass is known and, like body 3, at rest at 0.
    [to_relative, to_bodies] = tetherErrors.relativeMaps(eta);
    covariance = to_bodies * relative_covariance * to_bodies';
    addition = coa.filter.tetherCurvatureCovariance(to_bodies * relative, ...
                                                    covariance, eta);
    moment = to_relative * addition * to_relative';
end

function [state, covariance] = correlatedPair(tc)
    % tc's tether, and an 18x18 covariance that correlates all bodies.
    [~, to_bodies] = tetherErrors.relativeMaps(tc.eta);
    state = to_bodies * tc.relative;
    stream = RandStream("mt19937ar", "Seed", tc.seed);
    factor = 1e-3 * randn(stream, 18);
    covariance = factor * factor';
end
