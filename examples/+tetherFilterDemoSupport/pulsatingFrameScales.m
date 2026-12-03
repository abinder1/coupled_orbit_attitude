% Copyright (c) 2026 Andrew Binder

function [separation, separation_rate, separation_accel, rate, rate_dot] = ...
        pulsatingFrameScales(relative, total_gm)
    % PULSATINGFRAMESCALES Earth-Moon separation and Kepler time scaling.
    % relative has columns [position, velocity, acceleration]. total_gm and
    % all columns must use the same length and time units. The returned
    % separation derivatives and Kepler rate derivatives use that same time.
    arguments
        relative (3, 3) double {mustBeReal, mustBeFinite}
        total_gm (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    end

    position = relative(:, 1);
    velocity = relative(:, 2);
    acceleration = relative(:, 3);
    separation = norm(position);
    if separation == 0
        error('tetherFilterDemoSupport:pulsatingFrameScales:ZeroSeparation', ...
              'Earth-Moon separation must be nonzero.');
    end
    separation_rate = dot(position, velocity) / separation;
    separation_accel = (dot(velocity, velocity) + dot(position, acceleration) - ...
                        separation_rate^2) / separation;
    rate = sqrt(total_gm / separation^3);
    rate_dot = -1.5 * rate * separation_rate / separation;
end
