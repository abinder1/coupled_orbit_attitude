% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        EkfUpdateTest < matlab.unittest.TestCase
    % Tests for coa.filter.ekfUpdate (eq:pf-iekf-iteration, eq:pf-iekf-stop,
    % eq:pf-joseph-update)

    properties (Constant)
        state = testInputs.measurementState()
    end

    methods (Test)

        function scalarLinearCaseMatchesClosedForm(tc)
            % H = 1, P = 4, R = 1, prior 2, observation 3: the scalar Kalman closed form
            % K = P / (P + R) gives every output, including the residual covariance.
            prior_variance = 4;
            noise_variance = 1;
            model = @(x) affineModel(x, @(y) y, 1, noise_variance);

            [x_post, p_post, info] = coa.filter.ekfUpdate(2, prior_variance, ...
                                                          3, model);

            gain = prior_variance / (prior_variance + noise_variance);

            tc.verifyEqual(x_post, 2 + gain * 1, "AbsTol", 1e-14);
            tc.verifyEqual(p_post, (1 - gain) * prior_variance, "AbsTol", 1e-14);
            tc.verifyEqual(info.innovation, 1);
            tc.verifyEqual(info.innovation_covariance, 5);
            tc.verifyEqual(info.gain, gain, "AbsTol", 1e-14);
            tc.verifyEqual(info.residual, 3 - x_post, "AbsTol", 1e-14);
            % For the optimal gain, R - H*P+*H' = R*(1 - H*K) variance.
            tc.verifyEqual(info.residual_covariance, ...
                           noise_variance - p_post, "AbsTol", 1e-14);
        end

        function matchesInlineJosephUpdateForMeasurementModels(tc)
            % 18-state update with the real sensor models and wrapped angle rows,
            % against one Kalman step and Joseph covariance update written out here.
            covs = coa.meas.covariances(1, 1);
            prior_covariance = diag(1e-4 * (1:18));
            truth = tc.state + 1e-3 * (1:18)';
            prior = tc.state;

            model = @(x) coa.meas.models(x, coa.meas.sensorNames(), covs);
            observation = model(truth);
            angle_rows = (1:10)';

            [x_post, p_post, info] = coa.filter.ekfUpdate(prior, prior_covariance, ...
                                                          observation, model, ...
                                                          "angle_rows", angle_rows);

            [h, H, R] = model(prior);
            nu = observation - h;
            nu(angle_rows) = mod(nu(angle_rows) + pi, 2 * pi) - pi;
            S = H * prior_covariance * H' + R;
            K = (S \ (H * prior_covariance))';
            A = eye(18) - K * H;
            expected_covariance = A * prior_covariance * A' + K * R * K';
            expected_covariance = (expected_covariance + expected_covariance') / 2;

            % Both sides take the same Kalman and Joseph steps and agree to the
            % last bit today; 1e-10 is the test's earlier value, kept, not
            % derived. Every state entry is nonzero, so RelTol alone. The
            % covariance and gain have entries near zero, so their tolerance
            % scales with their norms.
            reordering = 1e-10;
            tc.verifyEqual(x_post, prior + K * nu, "RelTol", reordering);
            tc.verifyEqual(p_post, expected_covariance, ...
                           "AbsTol", reordering * norm(expected_covariance));
            tc.verifyEqual(info.innovation, nu, "AbsTol", 1e-12);
            tc.verifyEqual(info.gain, K, "AbsTol", reordering * norm(K));
        end

        function posteriorCovarianceIsSymmetricPositiveDefinite(tc)
            % A 3-state, 2-measurement affine model: the posterior covariance must be
            % exactly symmetric, positive definite and of smaller trace than the prior.
            model = @(x) affineModel(x, @(y) y(1:2) + y(2:3), [1, 1, 0; 0, 1, 1], ...
                                     0.1 * eye(2));
            prior_covariance = [2, 0.5, 0; 0.5, 1, 0.2; 0, 0.2, 3];

            [~, p_post] = coa.filter.ekfUpdate([1; 2; 3], prior_covariance, ...
                                               [3; 5], model);

            tc.verifyEqual(p_post, p_post');
            tc.verifyGreaterThan(min(eig(p_post)), 0);
            tc.verifyLessThan(trace(p_post), trace(prior_covariance));
        end

        function anglesAreWrappedAcrossBranchCut(tc)
            % Prior pi - 0.01 and observation -pi + 0.01 are 0.02 apart across the cut:
            % with angle_rows the innovation is 0.02 and the estimate stays near the
            % prior; without it the raw difference near -2*pi is kept.
            model = @(x) affineModel(x, @(y) y, 1, 1e-4);
            prior_angle = pi - 0.01;
            observation = -pi + 0.01;

            args = {prior_angle, 1e-2, observation, model};
            [x_wrapped, ~, wrapped] = coa.filter.ekfUpdate(args{:}, "angle_rows", 1);
            [~, ~, unwrapped] = coa.filter.ekfUpdate(args{:});

            tc.verifyEqual(wrapped.innovation, 0.02, "AbsTol", 1e-12);
            tc.verifyLessThan(abs(wrapped.residual), pi);
            tc.verifyEqual(unwrapped.innovation, observation - prior_angle, ...
                           "AbsTol", 1e-12);
            tc.verifyLessThan(abs(x_wrapped - prior_angle), 0.05);
        end

        function emptyMeasurementReturnsPrior(tc)
            % A measurement with zero rows must leave the state and covariance unchanged
            % and report an empty innovation.
            model = @(x) affineModel(x, @(~) zeros(0, 1), zeros(0, 2), zeros(0, 0));
            prior_covariance = [1, 0.1; 0.1, 2];

            args = {[1; 2], prior_covariance, zeros(0, 1), model};
            [x_post, p_post, info] = coa.filter.ekfUpdate(args{:});

            tc.verifyEqual(x_post, [1; 2]);
            tc.verifyEqual(p_post, prior_covariance);
            tc.verifyEmpty(info.innovation);
        end

        function singularInnovationCovarianceErrors(tc)
            % P = 0 and R = 0 make the innovation covariance zero, which must raise
            % SingularInnovationCovariance rather than divide by it.
            model = @(x) affineModel(x, @(y) y(1), [1, 0], 0);

            tc.verifyError(@() coa.filter.ekfUpdate([1; 2], zeros(2), 1, model), ...
                           'coa:filter:ekfUpdate:SingularInnovationCovariance');
        end

        function inconsistentSizesError(tc)
            % A covariance of the wrong size, an observation longer than the model
            % output and an angle row past the observation each raise SizeMismatch.
            model = @(x) affineModel(x, @(y) y(1), [1, 0], 1);

            tc.verifyError(@() coa.filter.ekfUpdate([1; 2], eye(3), 1, model), ...
                           'coa:filter:ekfUpdate:SizeMismatch');
            tc.verifyError(@() coa.filter.ekfUpdate([1; 2], eye(2), [1; 2], model), ...
                           'coa:filter:ekfUpdate:SizeMismatch');
            tc.verifyError(@() coa.filter.ekfUpdate([1; 2], eye(2), 1, model, ...
                                                    "angle_rows", 2), ...
                           'coa:filter:ekfUpdate:SizeMismatch');
        end

        function nonfiniteInputsError(tc)
            % A NaN observation must be rejected by the mustBeFinite validator.
            model = @(x) affineModel(x, @(y) y(1), [1, 0], 1);

            tc.verifyError(@() coa.filter.ekfUpdate([1; 2], eye(2), NaN, model), ...
                           'MATLAB:validators:mustBeFinite');
        end

        function singleIterationMatchesDefault(tc)
            % The default is one pass, a plain EKF: max_iterations = 1 must give
            % identical outputs on the 18-state sensor model and report one iteration.
            covs = coa.meas.covariances(1, 1);
            model = @(x) coa.meas.models(x, coa.meas.sensorNames(), covs);
            prior_covariance = diag(1e-4 * (1:18));
            observation = model(tc.state + 1e-3 * (1:18)');
            angle_rows = (1:10)';

            args = {tc.state, prior_covariance, observation, model, ...
                    "angle_rows", angle_rows};
            [x_default, p_default, info_default] = coa.filter.ekfUpdate(args{:});
            [x_one, p_one, info_one] = coa.filter.ekfUpdate(args{:}, ...
                                                            "max_iterations", 1);

            tc.verifyEqual(x_one, x_default);
            tc.verifyEqual(p_one, p_default);
            tc.verifyEqual(info_one.gain, info_default.gain);
            tc.verifyEqual(info_one.iterations, 1);
        end

        function linearModelConvergesInOneRelinearization(tc)
            % For an affine model relinearizing changes nothing, so the iterated update
            % equals the single pass and stops on the second iteration.
            model = @(x) affineModel(x, @(y) y(1:2) + y(2:3), [1, 1, 0; 0, 1, 1], ...
                                     0.1 * eye(2));
            prior_covariance = [2, 0.5, 0; 0.5, 1, 0.2; 0, 0.2, 3];
            args = {[1; 2; 3], prior_covariance, [3.5; 4.5], model};

            [x_single, p_single] = coa.filter.ekfUpdate(args{:});
            [x_iter, p_iter, info] = coa.filter.ekfUpdate(args{:}, "max_iterations", 5);

            tc.verifyEqual(x_iter, x_single, "AbsTol", 1e-12);
            tc.verifyEqual(p_iter, p_single, "AbsTol", 1e-12);
            tc.verifyEqual(info.iterations, 2);
        end

        function iterationReducesErrorForNonlinearRange(tc)
            % Range to the origin with a prior uncertain mostly along x while the
            % range gradient is mostly along y: one linearization overshoots,
            % and iteration converges to the range-consistent estimate.
            model = @(x) rangeModel(x, 0.01);
            prior = [1; 3];
            prior_covariance = diag([16, 0.1]);
            observation = 5;

            args = {prior, prior_covariance, observation, model};
            one_pass = coa.filter.ekfUpdate(args{:});
            [iterated, ~, info] = coa.filter.ekfUpdate(args{:}, "max_iterations", 20);

            tc.verifyGreaterThan(abs(norm(one_pass) - 5), 1);
            tc.verifyLessThan(abs(norm(iterated) - 5), 0.01);
            tc.verifyGreaterThan(info.iterations, 1);
        end

        function convergedFlagTellsWhetherTheIterationsSettled(tc)
            % The strongly nonlinear range update needs more than three
            % iterations: cut short it says so, and with enough it converges.
            % A single pass is never tested, so it is not flagged converged.
            model = @(x) rangeModel(x, 0.01);
            args = {[1; 3], diag([16, 0.1]), 5, model, "max_iterations"};
            flag = @(count) convergedFlag(args{:}, count);

            tc.verifyFalse(flag(1));
            tc.verifyFalse(flag(3));
            tc.verifyTrue(flag(20));
        end

        function iterationKeepsFirstPassInnovation(tc)
            % info reports the innovation and its covariance from the first
            % linearization at the prior, so iterating on the range model leaves them.
            model = @(x) rangeModel(x, 0.01);
            args = {[1; 3], diag([16, 0.1]), 5, model};

            [~, ~, one_pass] = coa.filter.ekfUpdate(args{:});
            [~, ~, iterated] = coa.filter.ekfUpdate(args{:}, "max_iterations", 5);

            tc.verifyEqual(iterated.innovation, one_pass.innovation);
            tc.verifyEqual(iterated.innovation_covariance, ...
                           one_pass.innovation_covariance);
            tc.verifyLessThanOrEqual(iterated.iterations, 5);
        end

        function invalidIterationCountErrors(tc)
            % max_iterations of 0, -1 and 1.5 fail the positive-integer validators.
            model = @(x) affineModel(x, @(y) y(1), [1, 0], 1);
            call = @(count) coa.filter.ekfUpdate([1; 2], eye(2), 1, model, ...
                                                 "max_iterations", count);

            tc.verifyError(@() call(0), 'MATLAB:validators:mustBePositive');
            tc.verifyError(@() call(-1), 'MATLAB:validators:mustBePositive');
            tc.verifyError(@() call(1.5), 'MATLAB:validators:mustBeInteger');
        end

    end
end

function converged = convergedFlag(varargin)
    % The converged field of ekfUpdate's info struct.
    [~, ~, info] = coa.filter.ekfUpdate(varargin{:});
    converged = info.converged;
end

function [h, jacobian, noise_covariance] = rangeModel(x, noise_variance)
    % Range to the origin with its analytic Jacobian.
    h = norm(x);
    jacobian = x' / h;
    noise_covariance = noise_variance;
end

function [h, jacobian, noise_covariance] = affineModel(x, h_fn, jacobian, ...
                                                       noise_covariance)
    % Test measurement model returning every output regardless of nargout.
    h = h_fn(x);
end
