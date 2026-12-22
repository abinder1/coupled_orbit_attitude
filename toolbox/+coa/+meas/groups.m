% Copyright (c) 2026 Andrew Binder

function [selected, angle_rows] = groups(sensors)
    % GROUPS Metadata for the selected measurement-model sensors.
    %   [selected, angle_rows] = coa.meas.groups(sensors) returns
    %   the selected sensor groups in the stacked order of
    %   coa.meas.sensorNames (the order of the sensor table,
    %   private/sensorTable), whatever the order of the string array sensors
    %   (default: all). Each struct has fields name (sensor name),
    %   label (display text), and rows (row vector of indices into the
    %   stacked measurement). angle_rows is a column vector of angular rows
    %   to wrap in coa.filter.ekfUpdate. An empty sensors returns an empty
    %   struct array and a 0x1 angle vector.
    arguments
        sensors string = coa.meas.sensorNames()
    end

    catalog = sensorTable();
    names = [catalog.name];

    unknown = sensors(~ismember(sensors, names));
    if ~isempty(unknown)
        error('coa:meas:groups:UnknownSensor', ...
              'Unknown sensor(s) %s; valid sensors are %s.', ...
              strjoin(unknown, ', '), strjoin(names, ', '));
    end

    % Logical indexing keeps the table's stacked order. A group's rows run on
    % from the last group's; its angle rows are those of its angle
    % observations.
    selected = struct('name', {}, 'label', {}, 'rows', {});
    angle_rows = zeros(0, 1);
    offset = 0;
    for group = catalog(ismember(names, sensors))
        observations = group.observations;
        rows = offset + (1:sum([observations.rows]));
        is_angle = repelem([observations.angles], [observations.rows]);
        selected(end + 1) = struct('name', group.name, 'label', group.label, ...
                                   'rows', rows); %#ok<AGROW>
        angle_rows = [angle_rows; rows(is_angle)']; %#ok<AGROW>
        offset = offset + numel(rows);
    end
end
