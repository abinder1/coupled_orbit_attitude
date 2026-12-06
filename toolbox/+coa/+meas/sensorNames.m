% Copyright (c) 2026 Andrew Binder

function names = sensorNames()
    % SENSORNAMES Names of the measurement-model sensor groups, in stacked order.
    %   names = coa.meas.sensorNames() returns the 1x8 string array
    %       "ground_angles"         ground optical angles of r1, r2, r3
    %       "onboard_angles"        camera angles of r2 - r3 and star-tracker
    %                               angles of r2 - r1
    %       "camera_angular_size"   camera angular size of the tether
    %       "dsn_range"             DSN range of r1, r2, r3
    %       "dsn_range_rate"        DSN range rate of r1, r2, r3
    %       "crosslink_range"       crosslink range of r2 - r3 and r2 - r1
    %       "crosslink_range_rate"  crosslink range rate of r2 - r3 and r2 - r1
    %       "gnss_position"         lunar PN&T/GNSS position of r1, r2, r3
    %   Selected sensors are always stacked in this order. The sensor table
    %   (tab:sensor_list) in docs/derivations/ekf_equations.tex lists them.
    names = ["ground_angles", "onboard_angles", "camera_angular_size", ...
             "dsn_range", "dsn_range_rate", "crosslink_range", ...
             "crosslink_range_rate", "gnss_position"];
end
