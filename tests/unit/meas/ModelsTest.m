% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ModelsTest < matlab.unittest.TestCase
    % Tests for the stacked coa.meas measurement models
    % (eq:pf-measurement-chain-rule, eq:pf-relative-scaled-state,
    % eq:pf-sensor-group-jacobians)

    properties (TestParameter)
        state = {testInputs.measurementState()}
    end

    methods (Test)

        function allMeasurementJacobiansMatchFiniteDifferences(tc, state)
            % The stacked 30x18 Jacobian over all sensors must match central
            % differences of the stacked measurement; h, H and R must have their sizes.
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
            % For each sensor selection the adapter must give the rotating model at J*x,
            % with H = H_rot*J and the same R; H must match central differences, and
            % range rate must gain l_dot times each body's pulsating radius.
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
            % Each covariance must equal its hand-worked variance: 2, 5 and 10 arcsec,
            % 10 m and 1 m, 1 mm/s, scaled by the default ScenarioConfig length unit
            % and 2 km/s.
            config = coa.sim.ScenarioConfig();
            length_scale = config.length_scale;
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
            % An unknown name or a number given to groups, and an unknown name passed
            % through models, must raise coa:meas:groups:UnknownSensor.
            tc.verifyError(@() coa.meas.groups("laser_range"), ...
                           'coa:meas:groups:UnknownSensor');
            tc.verifyError(@() coa.meas.groups(255), ...
                           'coa:meas:groups:UnknownSensor');
            tc.verifyError(@() coa.meas.models(state, ...
                                               ["dsn_range", "laser"]), ...
                           'coa:meas:groups:UnknownSensor');
        end

        function measurementGroupsOnlyValidateRequestedCovariances(tc, state)
            % Values and Jacobians need no covariances; a struct holding only the GNSS
            % covariance suffices for a GNSS-only R of three eye(3) blocks; an empty
            % selection gives empty outputs with 18 Jacobian columns.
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
            % With body 1 at the origin, a value-only call must return its DSN range
            % of 0, while asking for the Jacobian there must raise
            % coa:meas:range:Singular.
            state(1:3) = 0;
            range_measurements = coa.meas.models(state, "dsn_range");

            tc.verifyEqual(range_measurements(1), 0);
            tc.verifyError(@() requestRangeMeasurementJacobian(state), ...
                           'coa:meas:range:Singular');
        end

        function measurementCovarianceMustBePositiveDefinite(tc, state)
            % A missing covariance must raise MissingCovariance; an asymmetric and a
            % singular GNSS covariance must each raise InvalidCovariance.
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

        function invalidInputsAreRejected(tc)
            % A NaN direction, a 17-element state and a zero length scale must each be
            % rejected by input validation.
            tc.verifyError(@() coa.meas.angles([1; 2; NaN]), ...
                           'MATLAB:validators:mustBeFinite');
            tc.verifyError(@() coa.meas.models(zeros(17, 1)), ...
                           'MATLAB:validation:IncompatibleSize');
            tc.verifyError(@() coa.meas.covariances(0, 1), ...
                           'MATLAB:validators:mustBePositive');
        end

    end

    methods (Test, TestTags = {'Slow'})
        % Slow: skipped by the quick command for normal commits (CLAUDE.md).

        function groupMetadataMatchesAllSensorSelections(tc, state)
            % For every subset of the 8 sensor groups, requested in reverse order, the
            % stacked names, labels, rows, angle rows, h, H and R must match the groups
            % evaluated one at a time, in catalog order.
            sizes = [6, 4, 1, 3, 3, 2, 2, 9];
            names = ["ground_angles", "onboard_angles", "camera_angular_size", ...
                     "dsn_range", "dsn_range_rate", "crosslink_range", ...
                     "crosslink_range_rate", "gnss_position"];
            labels = ["Ground optical angles", "Camera / star-tracker angles", ...
                      "Camera angular size", "DSN range", "DSN range rate", ...
                      "Crosslink range", "Crosslink range rate", "GNSS position"];
            tc.verifyEqual(coa.meas.sensorNames(), names);
            covariances = coa.meas.covariances(1, 1);
            group_count = numel(names);
            single_h = cell(1, group_count);
            single_jacobian = cell(1, group_count);
            single_covariance = cell(1, group_count);

            for group = 1:group_count
                [single_h{group}, single_jacobian{group}, ...
                 single_covariance{group}] = ...
                    coa.meas.models(state, names(group), covariances);
            end

            % Each bit of subset turns one group on: every selection once.
            for subset = 0:2^group_count - 1
                active = find(bitget(subset, 1:group_count));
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

function requestMeasurementCovariance(state, sensors, meas_covs)
    % Request the noise covariance, which validates meas_covs.
    [~, ~, ~] = coa.meas.models(state, sensors, meas_covs);
end

function requestRangeMeasurementJacobian(state)
    % Request the DSN range Jacobian of the stacked model.
    [~, ~] = coa.meas.models(state, "dsn_range");
end
