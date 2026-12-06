% Copyright (c) 2026 Andrew Binder

function [groups, angle_rows] = measurementGroups(sensors)
    % MEASUREMENTGROUPS Metadata for the selected measurement-model sensors.
    %   [groups, angle_rows] = coa.meas.measurementGroups(sensors) returns
    %   the selected sensor groups in the stacked order of
    %   coa.meas.sensorNames, whatever the order of the string array
    %   sensors (default: all). Each struct has fields name (sensor name),
    %   label (display text), and rows (row vector of indices into the
    %   stacked measurement). angle_rows is a column vector of angular rows
    %   to wrap in coa.filter.ekfUpdate. An empty sensors returns an empty
    %   struct array and a 0x1 angle vector.
    arguments
        sensors string = coa.meas.sensorNames()
    end

    names = coa.meas.sensorNames();
    labels = ["Ground optical angles", "Camera / star-tracker angles", ...
              "Camera angular size", "DSN range", "DSN range rate", ...
              "Crosslink range", "Crosslink range rate", "GNSS position"];
    sizes = [6, 4, 1, 3, 3, 2, 2, 9];
    angle_counts = [6, 4, 0, 0, 0, 0, 0, 0];
    unknown = sensors(~ismember(sensors, names));
    if ~isempty(unknown)
        error('coa:meas:measurementGroups:UnknownSensor', ...
              'Unknown sensor(s) %s; valid sensors are %s.', ...
              strjoin(unknown, ', '), strjoin(names, ', '));
    end

    groups = struct('name', {}, 'label', {}, 'rows', {});
    angle_rows = zeros(0, 1);
    offset = 0;
    for group = find(ismember(names, sensors))
        groups(end + 1) = struct('name', names(group), 'label', labels(group), ...
                                 'rows', offset + (1:sizes(group))); %#ok<AGROW>
        angle_rows = [angle_rows; ...
                      (offset + (1:angle_counts(group)))']; %#ok<AGROW>
        offset = offset + sizes(group);
    end
end
