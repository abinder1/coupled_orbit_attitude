% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        TetherInitialCovarianceTest < matlab.unittest.TestCase
    % Tests for coa.filter.tetherInitialCovariance (eq:pf-initial-error-map,
    % eq:pf-initial-covariance) and coa.filter.initialSigmaFields

    properties (Constant)
        % Any draw must pass; the seed is fixed only so a failure repeats.
        seed = 5
        eta = 0.3
        sigma = struct("com_position", 5, "com_velocity", 0.5, ...
                       "relative_position", 0.01, "relative_velocity", 0.002, ...
                       "payload_position", 2, "payload_velocity", 0.2)
    end

    methods (Test)

        function covarianceEqualsFactorProductAndIsSymmetric(tc)
            % P must be 18x18, equal A * A' for the returned factor A, be exactly
            % symmetric and be positive definite.
            [p, a] = coa.filter.tetherInitialCovariance(tc.eta, tc.sigma);

            tc.verifySize(p, [18, 18]);
            tc.verifyEqual(p, a * a', "AbsTol", 1e-14);
            tc.verifyEqual(p, p', "AbsTol", 0);
            tc.verifyGreaterThan(min(eig(p)), 0);
        end

        function relativeAndComStatesHaveRequestedSigmas(tc)
            % Mapped back to c = (1 - eta) p1 + eta p2 and r = p2 - p1, the position and
            % velocity blocks give c and r the requested sigmas, and the c and r
            % position errors are uncorrelated.
            p = coa.filter.tetherInitialCovariance(tc.eta, tc.sigma);
            e = tc.eta;
            % Map the body errors back to c = (1 - eta) p1 + eta p2 and
            % r = p2 - p1 (positions), and likewise for velocities.
            eye_3 = eye(3);
            body_to_com = [(1 - e) * eye_3, e * eye_3];
            body_to_rel = [-eye_3, eye_3];
            position_block = p(1:6, 1:6);
            velocity_block = p(10:15, 10:15);

            tc.verifyEqual(body_to_com * position_block * body_to_com', ...
                           tc.sigma.com_position^2 * eye_3, "AbsTol", 1e-12);
            tc.verifyEqual(body_to_rel * position_block * body_to_rel', ...
                           tc.sigma.relative_position^2 * eye_3, "AbsTol", 1e-12);
            tc.verifyEqual(body_to_com * velocity_block * body_to_com', ...
                           tc.sigma.com_velocity^2 * eye_3, "AbsTol", 1e-12);
            tc.verifyEqual(body_to_rel * velocity_block * body_to_rel', ...
                           tc.sigma.relative_velocity^2 * eye_3, "AbsTol", 1e-12);
            % COM and relative position errors are uncorrelated.
            tc.verifyEqual(body_to_com * position_block * body_to_rel', ...
                           zeros(3), "AbsTol", 1e-12);
        end

        function comErrorLeavesSeparationUnchanged(tc)
            % With zero relative sigmas, any draw from the factor moves both bodies
            % together, so the p2 - p1 and v2 - v1 errors are zero.
            sigma = tc.sigma;
            sigma.relative_position = 0;
            sigma.relative_velocity = 0;
            [~, a] = coa.filter.tetherInitialCovariance(tc.eta, sigma);

            stream = RandStream("mt19937ar", "Seed", tc.seed);
            error_state = a * randn(stream, 18, 1);

            tc.verifyEqual(error_state(4:6) - error_state(1:3), zeros(3, 1), ...
                           "AbsTol", 1e-12);
            tc.verifyEqual(error_state(13:15) - error_state(10:12), ...
                           zeros(3, 1), "AbsTol", 1e-12);
        end

        function payloadIsIndependentOfThePair(tc)
            % Body 3's position has no covariance with the positions of bodies 1 and
            % 2, its blocks are the payload sigmas squared, and positions are
            % uncorrelated with velocities.
            p = coa.filter.tetherInitialCovariance(tc.eta, tc.sigma);

            tc.verifyEqual(p(7:9, 1:6), zeros(3, 6), "AbsTol", 0);
            tc.verifyEqual(p(7:9, 7:9), tc.sigma.payload_position^2 * eye(3), ...
                           "AbsTol", 1e-14);
            tc.verifyEqual(p(16:18, 16:18), ...
                           tc.sigma.payload_velocity^2 * eye(3), "AbsTol", 1e-14);
            tc.verifyEqual(p(1:9, 10:18), zeros(9), "AbsTol", 0);
        end

        function equalMassesWithEqualSigmasGiveExpectedBodyVariance(tc)
            % Equal masses (eta = 0.5), COM sigma 3 and relative sigma 4: since
            % p1 = c - eta * r, body 1's position variance is 3^2 + 0.25 * 4^2 by hand.
            sigma = struct("com_position", 3, "com_velocity", 1, ...
                           "relative_position", 4, "relative_velocity", 2, ...
                           "payload_position", 1, "payload_velocity", 1);
            p = coa.filter.tetherInitialCovariance(0.5, sigma);

            % Var(p1) = sigma_c^2 + eta^2 * sigma_r^2
            tc.verifyEqual(p(1, 1), 3^2 + 0.25 * 4^2, "AbsTol", 1e-12);
        end

        function requiresExactlyTheListedSigmaFields(tc)
            % coa.filter.initialSigmaFields must list exactly the sigma fields, and
            % removing any one of them must raise the MissingField error id.
            names = coa.filter.initialSigmaFields();
            tc.verifyEqual(sort(names), sort(string(fieldnames(tc.sigma))'));

            for name = names
                args = {tc.eta, rmfield(tc.sigma, name)};
                tc.verifyError(@() coa.filter.tetherInitialCovariance(args{:}), ...
                               "coa:filter:tetherInitialCovariance:MissingField");
            end
        end

        function invalidInputsErrorWithIdentifiers(tc)
            % A negative sigma, a missing field and a mass fraction of 1.2 must raise
            % InvalidSigma, MissingField and InvalidMassFraction respectively.
            bad = tc.sigma;
            bad.com_position = -1;

            tc.verifyError(@() coa.filter.tetherInitialCovariance(tc.eta, bad), ...
                           "coa:filter:tetherInitialCovariance:InvalidSigma");

            missing = rmfield(tc.sigma, "payload_velocity");
            args = {tc.eta, missing};

            tc.verifyError(@() coa.filter.tetherInitialCovariance(args{:}), ...
                           "coa:filter:tetherInitialCovariance:MissingField");

            args = {1.2, tc.sigma};

            tc.verifyError(@() coa.filter.tetherInitialCovariance(args{:}), ...
                           "coa:filter:tetherInitialCovariance:" + ...
                           "InvalidMassFraction");
        end

    end
end
