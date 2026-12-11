% Copyright (c) 2026 Andrew Binder

function positions = keplerPositions(elements, mu, t)
    % KEPLERPOSITIONS Two-body positions of a set of satellites.
    %   positions = lunarPntDopSupport.keplerPositions(elements, mu, t)
    %   propagates each satellite on its fixed Keplerian ellipse (no
    %   perturbations: the frozen-orbit elements are taken as constant over
    %   the sampled window).
    %
    %   elements  struct with N-by-1 fields a [km], e [-], i_deg, raan_deg,
    %             argp_deg, m0_deg (mean anomaly at t = 0) [deg]
    %   mu        central-body gravitational parameter [km^3/s^2]
    %   t         1-by-K sample times [s]
    %   positions 3-by-N-by-K positions in the elements' reference frame [km]
    %
    %   Standard two-body relations (Vallado, Fundamentals of Astrodynamics
    %   and Applications, Sec. 2.2-2.3); not a derivation of this repository.
    arguments
        elements (1, 1) struct
        mu (1, 1) double {mustBePositive}
        t (1, :) double
    end

    a = elements.a(:);
    e = elements.e(:);
    n_sat = numel(a);

    % Mean anomaly at every sample, then Newton iterations on Kepler's equation.
    mean_motion = sqrt(mu ./ a.^3);
    mean_anomaly = deg2rad(elements.m0_deg(:)) + mean_motion .* t;
    eccentric = mean_anomaly + e .* sin(mean_anomaly);
    for iteration = 1:50
        step = (eccentric - e .* sin(eccentric) - mean_anomaly) ./ ...
               (1 - e .* cos(eccentric));
        eccentric = eccentric - step;
        if max(abs(step), [], 'all') < 1e-13
            break
        end
    end

    % Perifocal coordinates, N-by-K each.
    x_pqw = a .* (cos(eccentric) - e);
    y_pqw = a .* sqrt(1 - e.^2) .* sin(eccentric);

    positions = zeros(3, n_sat, numel(t));
    for k = 1:n_sat
        rotation = perifocalToReference(deg2rad(elements.raan_deg(k)), ...
                                        deg2rad(elements.i_deg(k)), ...
                                        deg2rad(elements.argp_deg(k)));
        positions(:, k, :) = reshape(rotation(:, 1:2) * [x_pqw(k, :); y_pqw(k, :)], ...
                                     3, 1, []);
    end
end

function rotation = perifocalToReference(raan, inclination, argp)
    % Rz(raan) * Rx(inclination) * Rz(argp): perifocal axes to the reference frame.
    rz = @(angle) [cos(angle), -sin(angle), 0; sin(angle), cos(angle), 0; 0, 0, 1];
    rx = @(angle) [1, 0, 0; 0, cos(angle), -sin(angle); 0, sin(angle), cos(angle)];
    rotation = rz(raan) * rx(inclination) * rz(argp);
end
