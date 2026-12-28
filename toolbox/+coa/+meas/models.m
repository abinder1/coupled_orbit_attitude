% Copyright (c) 2026 Andrew Binder

function [h, dh_dstate, noise_cov] = models(state, sensors, meas_covs)
    % MODELS Stacked measurements and Jacobian for selected sensor groups.
    %   h = coa.meas.models(state, sensors) evaluates every sensor
    %   group named in the string array sensors (default: all) at the 18x1
    %   EKF state [r1; r2; r3; v1; v2; v3] and returns the measurements
    %   stacked in the order of coa.meas.sensorNames (bodies in order within
    %   a group), whatever the order of sensors.
    %
    %   [h, dh_dstate] = coa.meas.models(state, sensors) also returns
    %   the stacked measurement Jacobian dh/dstate (numel(h)-by-18).
    %   The Jacobian is computed only when requested. An empty sensors returns
    %   empty measurements, a 0x18 Jacobian, and (if requested) a 0x0
    %   covariance.
    %
    %   [h, dh_dstate, noise_cov] = ...
    %       coa.meas.models(state, sensors, meas_covs)
    %   also returns the measurement noise covariance (numel(h)-by-numel(h)),
    %   block diagonal over the selected groups and rows. Sample noise outside
    %   the function, e.g. h + mvnrnd(zeros(1, numel(h)), noise_cov)'. meas_covs
    %   is a struct with one covariance per sensor, applied to each measurement
    %   that sensor makes:
    %       ground_angles       2x2  [alpha; delta] noise, rad^2
    %       camera_angles       2x2  [alpha; delta] noise, rad^2 (onboard_angles
    %                                rows 1-2)
    %       star_tracker_angles 2x2  [alpha; delta] noise, rad^2 (onboard_angles
    %                                rows 3-4)
    %       camera_angular_size 1x1  angular size noise, rad^2
    %       dsn_range           1x1  range noise, state length units^2
    %       dsn_range_rate      1x1  range-rate noise, state speed units^2
    %       crosslink_range     1x1  range noise, state length units^2
    %       crosslink_range_rate 1x1  range-rate noise, state speed units^2
    %       gnss_position       3x3  position noise, state length units^2
    %   Only the fields needed by the selected groups must be present.
    %   Requested covariances must be finite, real, symmetric, and positive
    %   definite.
    %   Covariances are checked only when noise_cov is requested.
    %
    %   Sensor groups, in stacked order:
    %       ground_angles         Ground optical angles of r1, r2, r3 (6 rows)
    %       onboard_angles        Onboard camera angles of r2 - r3 and
    %                             star-tracker angles of r2 - r1 (4 rows)
    %       camera_angular_size   Onboard camera angular size of the tether
    %                             (1 row)
    %       dsn_range             DSN ground radar range of r1, r2, r3 (3 rows)
    %       dsn_range_rate        DSN ground radar range rate of r1, r2, r3
    %                             (3 rows)
    %       crosslink_range       RF crosslink range of r2 - r3 and r2 - r1
    %                             (2 rows)
    %       crosslink_range_rate  RF crosslink Doppler (range rate) of r2 - r3
    %                             and r2 - r1 (2 rows)
    %       gnss_position         Lunar PN&T/GNSS position of r1, r2, r3
    %                             (9 rows)
    %   Implements eq:pf-sensor-group-jacobians (docs/derivations/pulsating_filter.tex).
    arguments
        state (18, 1) double {mustBeFinite}
        sensors string = coa.meas.sensorNames()
        meas_covs (1, 1) struct = struct()
    end

    % Covariances are only needed, and so only checked, when noise_cov is requested.
    if nargout > 2
        plan = coa.meas.plan(sensors, meas_covs);
        [h, dh_dstate] = coa.meas.evaluatePlan(plan, state);
        noise_cov = plan.noise;
    elseif nargout > 1
        [h, dh_dstate] = coa.meas.evaluatePlan(coa.meas.plan(sensors), state);
    else
        h = coa.meas.evaluatePlan(coa.meas.plan(sensors), state);
    end
end
