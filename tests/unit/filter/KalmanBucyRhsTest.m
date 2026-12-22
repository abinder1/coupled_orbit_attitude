% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        KalmanBucyRhsTest < matlab.unittest.TestCase
    % Tests for the right-hand sides coa.filter.kalmanBucy.rate, robustRhs,
    % informationRhs, squareRootRhs and hamiltonianRhs (eq:riccati, eq:kb-robust,
    % eq:kb-information, eq:kb-information-robust, eq:kb-sqrt, eq:kb-hamiltonian),
    % against the Riccati formula on random matrices.
    methods (Test)

        function rateMatchesRiccatiFormula(tc)
            % eq:riccati term by term, and K = P H' R^-1, on random matrices.
            rng(3, 'twister');
            n = 5;
            m = 2;
            A = randn(n);
            P = A * A' + eye(n);
            F = randn(n);
            B = randn(n, 2);
            W = B * B';
            H = randn(m, n);
            C = randn(m);
            R = C * C' + eye(m);
            f = randn(n, 1);
            dynamics = @(~, ~) deal(f, F, W);
            model = @(x) deal(H * x, H, R);

            [rate, P_dot, K] = coa.filter.kalmanBucy.rate(0, randn(n, 1), P, ...
                                                          dynamics, model);
            expected = F * P + P * F' + W - P * H' / R * H * P;
            tc.verifyEqual(rate, f);
            tc.verifyEqual(P_dot, expected, 'AbsTol', 1e-12);
            tc.verifyEqual(K, P * H' / R, 'AbsTol', 1e-12);
            tc.verifyEqual(P_dot, P_dot');
        end

        function informationRateIsDerivativeOfInverse(tc)
            % eq:kb-information: d(P^-1)/dt = -P^-1 P-dot P^-1 for the Riccati P-dot,
            % and the robust information state recovers the same estimate.
            rng(5, 'twister');
            n = 4;
            A = randn(n);
            P = A * A' + eye(n);
            F = randn(n);
            B = randn(n, 2);
            W = B * B';
            H = randn(2, n);
            R = diag([0.3, 0.7]);
            x = randn(n, 1);
            f = randn(n, 1);
            dynamics = @(~, ~) deal(f, F, W);
            model = @(y) deal(H * y, H, R);
            z = randn(2, 1);
            c = randn(2, 1);
            record = @(~) deal(z, c);

            information = inv(P);
            eta = information * x - H' / R * z;
            packed = [eta; information(:)];
            [rate, state, covariance] = ...
                coa.filter.kalmanBucy.informationRhs(0, packed, record, dynamics, ...
                                                     model);
            [~, P_dot] = coa.filter.kalmanBucy.rate(0, x, P, dynamics, model);
            tc.verifyEqual(state, x, 'AbsTol', 1e-10);
            tc.verifyEqual(covariance, P, 'AbsTol', 1e-10);
            tc.verifyEqual(reshape(rate(n + 1:end), n, n), ...
                           -information * P_dot * information, 'AbsTol', 1e-10);

            % Robust-state rates agree: d(I x)/dt from both forms, using the
            % covariance form's xi-dot and K-dot to build x-dot.
            K = P * H' / R;
            xi = x - K * z;
            robust = coa.filter.kalmanBucy.robustRhs(0, [xi; P(:)], record, ...
                                                     dynamics, model);
            K_dot = P_dot * H' / R;
            % x-dot excluding dz: xi-dot + K-dot z~ + K c (since dz~ = dz - c dt).
            x_dot = robust(1:n) + K_dot * z + K * c;
            y_dot = -information * P_dot * information * x + information * x_dot;
            tc.verifyEqual(rate(1:n) + H' / R * c, y_dot, 'AbsTol', 1e-9);
        end

        function squareRootRateReproducesRiccati(tc)
            % eq:kb-sqrt: S-dot S' + S S-dot' is the Riccati rate, and the
            % robust state rate matches the covariance form's.
            [n, P, dynamics, model, record, x] = randomProblem(11);
            S = chol(P, 'lower') * orth(randn(n));
            [~, H, R] = model(x);
            [z, ~] = record(0);
            xi = x - P * H' / R * z;

            [rate, state, covariance] = ...
                coa.filter.kalmanBucy.squareRootRhs(0, [xi; S(:)], record, ...
                                                    dynamics, model);
            S_dot = reshape(rate(n + 1:end), n, n);
            [~, P_dot] = coa.filter.kalmanBucy.rate(0, x, P, dynamics, model);
            robust = coa.filter.kalmanBucy.robustRhs(0, [xi; P(:)], record, ...
                                                     dynamics, model);
            tc.verifyEqual(state, x, 'AbsTol', 1e-10);
            tc.verifyEqual(covariance, P, 'AbsTol', 1e-10);
            tc.verifyEqual(S_dot * S' + S * S_dot', P_dot, 'AbsTol', 1e-10);
            tc.verifyEqual(rate(1:n), robust(1:n), 'AbsTol', 1e-10);
        end

        function hamiltonianRateReproducesRiccati(tc)
            % eq:kb-hamiltonian: d(Y X^-1)/dt = (Y-dot - P X-dot) X^-1 is the
            % Riccati rate for any invertible X, and the robust state rate
            % matches the covariance form's.
            [n, P, dynamics, model, record, x] = randomProblem(13);
            X = eye(n) + 0.3 * randn(n);
            Y = P * X;
            [~, H, R] = model(x);
            [z, ~] = record(0);
            xi = x - P * H' / R * z;

            packed = [xi; X(:); Y(:)];
            [rate, state, covariance] = ...
                coa.filter.kalmanBucy.hamiltonianRhs(0, packed, record, dynamics, ...
                                                     model);
            X_dot = reshape(rate(n + 1:n + n^2), n, n);
            Y_dot = reshape(rate(n + n^2 + 1:end), n, n);
            [~, P_dot] = coa.filter.kalmanBucy.rate(0, x, P, dynamics, model);
            robust = coa.filter.kalmanBucy.robustRhs(0, [xi; P(:)], record, ...
                                                     dynamics, model);
            tc.verifyEqual(state, x, 'AbsTol', 1e-10);
            tc.verifyEqual(covariance, P, 'AbsTol', 1e-10);
            tc.verifyEqual((Y_dot - P * X_dot) / X, P_dot, 'AbsTol', 1e-9);
            tc.verifyEqual(rate(1:n), robust(1:n), 'AbsTol', 1e-10);
        end

        function mismatchedSizesError(tc)
            % A covariance that does not match the state is rejected.
            dynamics = @(~, x) deal(x, eye(2), eye(2));
            model = @(x) deal(x, eye(2), eye(2));
            tc.verifyError(@() coa.filter.kalmanBucy.rate(0, [1; 2], eye(3), ...
                                                          dynamics, model), ...
                           'coa:filter:kalmanBucy:SizeMismatch');
        end

    end

end

function [n, covariance, dynamics, model, record, x] = randomProblem(seed)
    % A random 4-state problem with two measurements, for rate identities.
    rng(seed, 'twister');
    n = 4;
    A = randn(n);
    covariance = A * A' + eye(n);
    jacobian = randn(n);
    B = randn(n, 2);
    density = B * B';
    measurement_jacobian = randn(2, n);
    noise_density = diag([0.3, 0.7]);
    f = randn(n, 1);
    dynamics = @(~, ~) deal(f, jacobian, density);
    model = @(y) deal(measurement_jacobian * y, measurement_jacobian, noise_density);
    z = randn(2, 1);
    c = randn(2, 1);
    record = @(~) deal(z, c);
    x = randn(n, 1);
end
