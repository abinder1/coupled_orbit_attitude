% Copyright (c) 2026 Andrew Binder

classdef ModelsTest < matlab.unittest.TestCase
    % Tests for coa.meas measurement models and primitives
    % (eq:pf-measurement-chain-rule, eq:pf-relative-scaled-state, eq:pf-range-partials,
    % eq:pf-sensor-group-jacobians)

    properties (TestParameter)
        state = {
                 [0.3; 0.2; 0.1; 0.35; 0.1; 0.15; -0.5; 0.4; 0.2; ...
                  0.1; -0.2; 0.3; 0.05; 0.4; -0.1; 0.2; 0.1; -0.3]
                }
    end

    methods (Test)

        function primitiveJacobiansMatchFiniteDifferences(tc)
            % Check that primitive Jacobians match finite differences.
            rho = [0.3; -0.4; 0.7];
            rho_2 = [-0.2; 0.8; 0.5];
            rho_dot = [0.1; 0.2; -0.3];

            [~, angles_jacobian] = coa.meas.angles(rho);
            angles_fd = centralDifferenceJacobian(@(x) coa.meas.angles(x), rho);

            tc.verifyEqual(angles_jacobian, angles_fd, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);

            [~, size_jacobian_1, size_jacobian_2] = ...
                coa.meas.angularSize(rho, rho_2);
            size_of_1 = @(x) coa.meas.angularSize(x, rho_2);
            size_of_2 = @(x) coa.meas.angularSize(rho, x);
            size_fd_1 = centralDifferenceJacobian(size_of_1, rho);
            size_fd_2 = centralDifferenceJacobian(size_of_2, rho_2);

            tc.verifyEqual(size_jacobian_1, size_fd_1, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);
            tc.verifyEqual(size_jacobian_2, size_fd_2, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);

            [~, range_jacobian] = coa.meas.range(rho);
            range_fd = centralDifferenceJacobian(@(x) coa.meas.range(x), rho);

            tc.verifyEqual(range_jacobian, range_fd, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);

            [~, rate_jacobian, rate_velocity_jacobian] = ...
                coa.meas.rangeRate(rho, rho_dot);
            rate_of_position = @(x) coa.meas.rangeRate(x, rho_dot);
            rate_of_velocity = @(x) coa.meas.rangeRate(rho, x);
            rate_fd = centralDifferenceJacobian(rate_of_position, rho);
            rate_velocity_fd = centralDifferenceJacobian(rate_of_velocity, rho_dot);

            tc.verifyEqual(rate_jacobian, rate_fd, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);
            tc.verifyEqual(rate_velocity_jacobian, rate_velocity_fd, ...
                           "AbsTol", 1e-7, "RelTol", 1e-7);

            [~, pnt_jacobian] = coa.meas.pnt(rho);

            tc.verifyEqual(pnt_jacobian, eye(3));
        end

        function primitiveValueOnlyCallsAllowJacobianSingularities(tc)
            % Check that primitive value only calls allow Jacobian singularities.
            tc.verifyEqual(coa.meas.range(zeros(3, 1)), 0);
            tc.verifyError(@() requestRangeJacobianAtOrigin(), ...
                           'coa:meas:range:Singular');

            tc.verifyEqual(coa.meas.angularSize([1; 0; 0], [2; 0; 0]), 0);
            tc.verifyEqual(coa.meas.angularSize([1; 0; 0], [-2; 0; 0]), pi);
            tc.verifyError(@() requestAngularSizeJacobianAtAlignment(), ...
                           'coa:meas:angularSize:Singular');
        end

        function allMeasurementJacobiansMatchFiniteDifferences(tc, state)
            % Check that all measurement Jacobians match finite differences.
            covariances = coa.meas.covariances(1, 1);
            model = @coa.meas.models;
            [h, dh_dstate, noise_cov] = model(state, coa.meas.sensorNames(), ...
                                              covariances);

            tc.verifySize(h, [30, 1]);
            tc.verifySize(dh_dstate, [30, 18]);
            tc.verifySize(noise_cov, [30, 30]);

            model_of_state = @(x) coa.meas.models(x);
            numeric_jacobian = centralDifferenceJacobian(model_of_state, state);

            tc.verifyEqual(dh_dstate, numeric_jacobian, ...
                           "AbsTol", 2e-6, "RelTol", 2e-6);
        end

        function pulsatingMeasurementsMatchRotatingModelsAndJacobians(tc, state)
            % Check that pulsating measurements match rotating models and Jacobians.
            J = coa.frame.pulsatingThreeBodyJacobian(1.3, 0.08);
            covariances = coa.meas.covariances(1, 1);
            adapter = @coa.meas.pulsatingMeasurementModels;
            rotating_model = @coa.meas.models;
            names = coa.meas.sensorNames();
            selections = [{strings(1, 0)}, num2cell(names), {names}];

            for selection = selections
                sensors = selection{1};
                [actual, H, R] = adapter(state, J, sensors, covariances);
                [expected, H_rot, R_rot] = rotating_model(J * state, sensors, ...
                                                          covariances);
                tc.verifyEqual(actual, expected, 'AbsTol', 1e-14);
                tc.verifyEqual(H, H_rot * J, 'AbsTol', 1e-14);
                tc.verifyEqual(R, R_rot, 'AbsTol', 0);
                tc.verifyEqual(adapter(state, J, sensors), expected, 'AbsTol', 1e-14);
            end

            model = @(x) adapter(x, J);
            [~, H] = adapter(state, J);
            numeric = centralDifferenceJacobian(model, state);

            tc.verifyEqual(H, numeric, 'AbsTol', 3e-6, 'RelTol', 3e-6);

            J_without_rate = coa.frame.pulsatingThreeBodyJacobian(1.3, 0);
            with_rate = adapter(state, J, "dsn_range_rate");
            without_rate = adapter(state, J_without_rate, "dsn_range_rate");
            radii = vecnorm(reshape(state(1:9), 3, 3))';

            tc.verifyEqual(with_rate - without_rate, 0.08 * radii, 'AbsTol', 1e-14);
        end

        function nominalMeasurementCovariancesUseConfiguredSensorAccuracies(tc)
            % Check that nominal measurement covariances use configured sensor
            % accuracies.
            length_scale = 384400;
            speed_scale = 2;
            covariances = coa.meas.covariances(length_scale, speed_scale);
            arcsec = pi / 180 / 3600;
            meter = 1e-3 / length_scale;
            meter_per_sec = 1e-3 / speed_scale;

            tc.verifyEqual(covariances.ground_angles, (2 * arcsec)^2 * eye(2));
            tc.verifyEqual(covariances.camera_angles, (5 * arcsec)^2 * eye(2));
            tc.verifyEqual(covariances.star_tracker_angles, (10 * arcsec)^2 * eye(2));
            tc.verifyEqual(covariances.camera_angular_size, 2 * (5 * arcsec)^2);
            tc.verifyEqual(covariances.dsn_range, (10 * meter)^2);
            tc.verifyEqual(covariances.dsn_range_rate, (1e-3 * meter_per_sec)^2);
            tc.verifyEqual(covariances.crosslink_range, (1 * meter)^2);
            tc.verifyEqual(covariances.crosslink_range_rate, (1e-3 * meter_per_sec)^2);
            tc.verifyEqual(covariances.gnss_position, (10 * meter)^2 * eye(3));
        end

        function unknownSensorNamesAreRejected(tc, state)
            % Check that unknown sensor names are rejected.
            tc.verifyError(@() coa.meas.groups("laser_range"), ...
                           'coa:meas:groups:UnknownSensor');
            tc.verifyError(@() coa.meas.groups(255), ...
                           'coa:meas:groups:UnknownSensor');
            tc.verifyError(@() coa.meas.models(state, ...
                                               ["dsn_range", "laser"]), ...
                           'coa:meas:groups:UnknownSensor');
        end

        function measurementGroupsOnlyValidateRequestedCovariances(tc, state)
            % Check that measurement groups only validate requested covariances.
            [h, dh_dstate] = coa.meas.models(state, "gnss_position");

            tc.verifySize(h, [9, 1]);
            tc.verifySize(dh_dstate, [9, 18]);

            gnss_cov = struct("gnss_position", eye(3));
            model = @coa.meas.models;
            [h, dh_dstate, noise_cov] = model(state, "gnss_position", gnss_cov);

            tc.verifySize(h, [9, 1]);
            tc.verifySize(dh_dstate, [9, 18]);
            tc.verifyEqual(noise_cov, eye(9));

            [h_empty, dh_empty, cov_empty] = ...
                coa.meas.models(state, strings(1, 0));
            tc.verifyEmpty(h_empty);
            tc.verifySize(dh_empty, [0, 18]);
            tc.verifySize(cov_empty, [0, 0]);
        end

        function measurementValueOnlyCallDoesNotRequireJacobian(tc, state)
            % Check that measurement value only call does not require Jacobian.
            state(1:3) = 0;
            range_measurements = coa.meas.models(state, "dsn_range");

            tc.verifyEqual(range_measurements(1), 0);
            tc.verifyError(@() requestRangeMeasurementJacobian(state), ...
                           'coa:meas:range:Singular');
        end

        function measurementCovarianceMustBePositiveDefinite(tc, state)
            % Check that measurement covariance must be positive definite.
            gnss = "gnss_position";
            bad_cov_1 = struct("gnss_position", [1, 1, 0; 0, 1, 0; 0, 0, 1]);
            bad_cov_2 = struct("gnss_position", diag([1, 1, 0]));

            tc.verifyError(@() requestMeasurementCovariance(state, gnss, struct()), ...
                           'coa:meas:models:MissingCovariance');
            tc.verifyError(@() requestMeasurementCovariance(state, gnss, bad_cov_1), ...
                           'coa:meas:models:InvalidCovariance');
            tc.verifyError(@() requestMeasurementCovariance(state, gnss, bad_cov_2), ...
                           'coa:meas:models:InvalidCovariance');
        end

        function invalidInputsAreRejected(tc, state)
            % Check that invalid inputs are rejected.
            tc.verifyError(@() coa.meas.angles([1; 2; NaN]), ?MException);
            tc.verifyError(@() coa.meas.models(zeros(17, 1)), ...
                           ?MException);
            tc.verifyError(@() coa.meas.covariances(0, 1), ...
                           ?MException);
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function groupMetadataMatchesAllSensorSelections(tc, state)
            % Check that group metadata matches all sensor selections.
            sizes = [6, 4, 1, 3, 3, 2, 2, 9];
            names = ["ground_angles", "onboard_angles", "camera_angular_size", ...
                     "dsn_range", "dsn_range_rate", "crosslink_range", ...
                     "crosslink_range_rate", "gnss_position"];
            labels = ["Ground optical angles", "Camera / star-tracker angles", ...
                      "Camera angular size", "DSN range", "DSN range rate", ...
                      "Crosslink range", "Crosslink range rate", "GNSS position"];
            tc.verifyEqual(coa.meas.sensorNames(), names);
            covariances = coa.meas.covariances(1, 1);
            single_h = cell(1, 8);
            single_jacobian = cell(1, 8);
            single_covariance = cell(1, 8);

            for group = 1:8
                [single_h{group}, single_jacobian{group}, ...
                 single_covariance{group}] = ...
                    coa.meas.models(state, names(group), covariances);
            end

            for subset = 0:255
                active = find(bitget(subset, 1:8));
                % Reverse the request to check that order does not matter.
                sensors = names(fliplr(active));
                [groups, angle_rows] = coa.meas.groups(sensors);
                [h, jacobian, covariance] = ...
                    coa.meas.models(state, sensors, covariances);
                tc.verifyEqual(reshape(string({groups.name}), 1, []), names(active));
                tc.verifyEqual(angle_rows, ...
                               (1:(6 * bitget(subset, 1) + 4 * bitget(subset, 2)))');
                offset = 0;

                for k = 1:numel(active)
                    group = active(k);
                    rows = offset + (1:sizes(group));

                    tc.verifyEqual(groups(k).label, labels(group));
                    tc.verifyEqual(groups(k).rows, rows);
                    tc.verifyEqual(h(rows), single_h{group});
                    tc.verifyEqual(jacobian(rows, :), single_jacobian{group});
                    tc.verifyEqual(covariance(rows, rows), single_covariance{group});
                    offset = offset + sizes(group);
                end

                tc.verifySize(h, [offset, 1]);
                tc.verifySize(jacobian, [offset, 18]);
                tc.verifySize(covariance, [offset, offset]);
            end
        end

    end
end

function jacobian = centralDifferenceJacobian(f, x)
    % Central-difference Jacobian of f at x, with steps of 1e-6 * max(1, |x_k|).
    output = f(x);
    jacobian = zeros(numel(output), numel(x));

    for k = 1:numel(x)
        step = 1e-6 * max(1, abs(x(k)));
        perturbation = zeros(size(x));
        perturbation(k) = step;
        jacobian(:, k) = (f(x + perturbation) - f(x - perturbation)) / ...
                         (2 * step);
    end
end

function requestRangeJacobianAtOrigin()
    % Request the range Jacobian where it is singular.
    [~, ~] = coa.meas.range(zeros(3, 1));
end

function requestAngularSizeJacobianAtAlignment()
    % Request the angular-size Jacobian for parallel vectors.
    [~, ~, ~] = coa.meas.angularSize([1; 0; 0], [2; 0; 0]);
end

function requestMeasurementCovariance(state, sensors, meas_covs)
    % Request the noise covariance, which validates meas_covs.
    [~, ~, ~] = coa.meas.models(state, sensors, meas_covs);
end

function requestRangeMeasurementJacobian(state)
    % Request the DSN range Jacobian of the stacked model.
    [~, ~] = coa.meas.models(state, "dsn_range");
end
