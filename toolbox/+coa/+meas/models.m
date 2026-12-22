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
    if nargout < 3
        meas_covs = [];
    end
    compute_jacobian = nargout > 1;

    [h, dh_dstate, noise_cov] = stackGroups(coa.meas.groups(sensors), state, ...
                                            meas_covs, compute_jacobian);
end

function [h, dh_dstate, noise_cov] = stackGroups(groups, state, meas_covs, ...
                                                 compute_jacobian)
    % STACKGROUPS Stack the selected groups' measurements, Jacobian and noise.
    %   groups comes from coa.meas.groups; their observations come from the
    %   sensor table (private/sensorTable). meas_covs is empty when noise is
    %   not requested, and dh_dstate rows are zero unless compute_jacobian.
    catalog = sensorTable();
    h = zeros(0, 1);
    dh_dstate = zeros(0, coa.util.stateLength());
    noise_cov = zeros(0, 0);

    % Stack each group's observations and grow the block-diagonal noise.
    for group = groups
        for observation = catalog([catalog.name] == group.name).observations
            [observation_h, observation_dh] = ...
                evaluate(observation, state, compute_jacobian);
            h = [h; observation_h]; %#ok<AGROW>
            dh_dstate = [dh_dstate; observation_dh]; %#ok<AGROW>
            noise_cov = blkdiag(noise_cov, ...
                                requireCovariance(meas_covs, observation.covariance, ...
                                                  numel(observation_h)));
        end
    end
end

function [h, dh_dstate] = evaluate(entry, state, compute_jacobian)
    % Evaluate one observation and, if requested, its chain-rule Jacobian.
    % entry is one observation of the sensor table; returns the measurement
    % and its rows of dh/dstate (zeros when compute_jacobian is false).
    inputs = cellfun(@(selector) selector * state, entry.selectors, ...
                     'UniformOutput', false);
    if ~compute_jacobian
        h = entry.primitive(inputs{:});
        dh_dstate = zeros(numel(h), numel(state));
        return
    end

    % One partial per input, then dh/dstate = sum_k dh/dinput_k * S_k.
    partials = cell(1, numel(inputs));
    [h, partials{:}] = entry.primitive(inputs{:});
    dh_dstate = partials{1} * entry.selectors{1};
    for k = 2:numel(partials)
        dh_dstate = dh_dstate + partials{k} * entry.selectors{k};
    end
end

%% Noise helpers

function covariance = requireCovariance(meas_covs, field, dimension)
    % Fetch a finite, real, symmetric positive-definite covariance.
    % An empty meas_covs means noise was not requested, so a placeholder is returned.
    if isempty(meas_covs)
        covariance = zeros(dimension);
        return
    end

    if ~isfield(meas_covs, field)
        error('coa:meas:models:MissingCovariance', ...
              'meas_covs.%s is required by the selected groups.', field);
    end
    covariance = meas_covs.(field);

    % chol succeeds (flag 0) only for a positive-definite matrix.
    valid = isequal(size(covariance), [dimension, dimension]) && ...
            isfloat(covariance) && isreal(covariance) && ...
            all(isfinite(covariance), 'all');
    if valid
        if issymmetric(covariance)
            [~, chol_flag] = chol(covariance);
            valid = chol_flag == 0;
        else
            valid = false;
        end
    end

    if ~valid
        error('coa:meas:models:InvalidCovariance', ...
              ['meas_covs.%s must be a finite, real, symmetric positive ' ...
               'definite %dx%d matrix.'], ...
              field, dimension, dimension);
    end
end
