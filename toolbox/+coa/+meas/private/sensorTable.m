% Copyright (c) 2026 Andrew Binder

function catalog = sensorTable()
    % SENSORTABLE The measurement-model sensor groups, in stacked order.
    %   catalog = sensorTable() returns a 1x8 struct array, one entry per sensor
    %   group, with fields name (string), label (display text) and
    %   observations, a struct array with one entry per primitive the group
    %   applies: primitive (a handle such as @coa.meas.range), covariance (the
    %   meas_covs field of its noise), selectors (one 3x18 selector matrix per
    %   input), rows (how many measurement rows it stacks) and angles (true
    %   when those rows are angles that ekfUpdate wraps). coa.meas.sensorNames,
    %   coa.meas.groups and coa.meas.models all read this one table; sensor
    %   numbers in the comments are the rows of tab:sensor_list in
    %   docs/derivations/ekf_equations.tex, which lists the groups in this
    %   order. To add a group, add one group(...) entry to buildCatalog (and
    %   run clear functions in a session that has already built the table).

    % The table never changes, and the filter reads it at every update, so it
    % is built once per MATLAB session.
    persistent cached
    if isempty(cached)
        cached = buildCatalog();
    end
    catalog = cached;
end

function catalog = buildCatalog()
    % The groups of sensorTable, built from the measurement primitives.
    P = @positionSelector;
    V = @velocitySelector;

    % Each primitive's measurement size, and whether its rows are wrapped
    % angles (angular size lies in [0, pi] and is never wrapped).
    angles = primitive(@coa.meas.angles, 2, true);
    angular_size = primitive(@coa.meas.angularSize, 1, false);
    slant_range = primitive(@coa.meas.range, 1, false);
    range_rate = primitive(@coa.meas.rangeRate, 1, false);
    position_fix = primitive(@coa.meas.pnt, 3, false);

    % Ground optical angles of r1, r2, r3 (eq:measurement-angles,
    % sensors 1-3).
    catalog = ...
        group("ground_angles", "Ground optical angles", ...
              [observation(angles, 'ground_angles', P(1)), ...
               observation(angles, 'ground_angles', P(2)), ...
               observation(angles, 'ground_angles', P(3))]);

    % Onboard camera angles of the catch mechanism seen from the payload,
    % r2 - r3, and star-tracker angles of the tether, r2 - r1 (sensors 4-5).
    catalog(end + 1) = ...
        group("onboard_angles", "Camera / star-tracker angles", ...
              [observation(angles, 'camera_angles', P(2) - P(3)), ...
               observation(angles, 'star_tracker_angles', P(2) - P(1))]);

    % Angle between the lines of sight from the payload to the tether ends,
    % r1 - r3 and r2 - r3 (eq:measurement-angular-size, sensor 6).
    catalog(end + 1) = ...
        group("camera_angular_size", "Camera angular size", ...
              observation(angular_size, 'camera_angular_size', ...
                          P(1) - P(3), P(2) - P(3)));

    % DSN range and range rate of each body (eq:measurement-range,
    % eq:measurement-range-rate, sensors 7-12).
    catalog(end + 1) = ...
        group("dsn_range", "DSN range", ...
              [observation(slant_range, 'dsn_range', P(1)), ...
               observation(slant_range, 'dsn_range', P(2)), ...
               observation(slant_range, 'dsn_range', P(3))]);
    catalog(end + 1) = ...
        group("dsn_range_rate", "DSN range rate", ...
              [observation(range_rate, 'dsn_range_rate', P(1), V(1)), ...
               observation(range_rate, 'dsn_range_rate', P(2), V(2)), ...
               observation(range_rate, 'dsn_range_rate', P(3), V(3))]);

    % RF crosslink range and Doppler, payload to catch mechanism (r2 - r3)
    % and catch mechanism to tether end (r2 - r1) (sensors 13-16).
    catalog(end + 1) = ...
        group("crosslink_range", "Crosslink range", ...
              [observation(slant_range, 'crosslink_range', P(2) - P(3)), ...
               observation(slant_range, 'crosslink_range', P(2) - P(1))]);
    catalog(end + 1) = ...
        group("crosslink_range_rate", "Crosslink range rate", ...
              [observation(range_rate, 'crosslink_range_rate', ...
                           P(2) - P(3), V(2) - V(3)), ...
               observation(range_rate, 'crosslink_range_rate', ...
                           P(2) - P(1), V(2) - V(1))]);

    % Lunar PN&T/GNSS position fix of each body (eq:measurement-pnt,
    % sensors 17-19).
    catalog(end + 1) = ...
        group("gnss_position", "GNSS position", ...
              [observation(position_fix, 'gnss_position', P(1)), ...
               observation(position_fix, 'gnss_position', P(2)), ...
               observation(position_fix, 'gnss_position', P(3))]);
end

function entry = group(name, label, observations)
    % One sensor group: its name, display label and observations.
    entry = struct('name', name, 'label', label, 'observations', observations);
end

function kind = primitive(handle, rows, angles)
    % A measurement primitive, its row count and whether its rows are angles.
    kind = struct('handle', handle, 'rows', rows, 'angles', angles);
end

function entry = observation(kind, covariance, varargin)
    % One primitive applied to the selected inputs, with its noise field.
    % kind comes from primitive; covariance names the meas_covs field;
    % varargin holds one selector matrix S_k per input, input_k = S_k * state,
    % so the Jacobian is sum_k dz/dinput_k * S_k.
    entry = struct('primitive', kind.handle, 'covariance', covariance, ...
                   'selectors', {varargin}, 'rows', kind.rows, ...
                   'angles', kind.angles);
end

%% State selectors
% A primitive's input is a linear function of the state, input = S * state,
% so the measurement Jacobian follows from the chain rule, dh/dstate =
% dh/dinput * S. Differences of bodies are differences of selectors, for
% example positionSelector(2) - positionSelector(3) for r2 - r3.

function selector = positionSelector(body)
    % 3x18 matrix picking the position of body 1, 2, or 3.
    identity = eye(coa.util.stateLength());
    selector = identity(coa.util.positionRows(body), :);
end

function selector = velocitySelector(body)
    % 3x18 matrix picking the velocity of body 1, 2, or 3.
    identity = eye(coa.util.stateLength());
    selector = identity(coa.util.velocityRows(body), :);
end
