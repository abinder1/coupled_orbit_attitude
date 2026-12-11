% Copyright (c) 2026 Andrew Binder

function sweep = coneSweep(n_sat, theta_deg, n_draws, seed)
    % CONESWEEP DOP of satellites confined to a cone, against its half-angle.
    %   sweep = lunarPntDopSupport.coneSweep(n_sat, theta_deg, n_draws, seed)
    %   tests the narrow-cone heuristics of
    %   docs/notes/kalman_bucy_lunar_pnt_followup.md on idealized geometries
    %   seen from the cone apex (the user), with the cone axis along -e_r:
    %     filled  n_sat lines of sight uniform in solid angle inside the
    %             cone, n_draws random draws, median DOP per half-angle
    %     ring    n_sat - 1 lines of sight evenly spaced on the cone edge,
    %             plus one on the axis (deterministic)
    %   and returns the large-n closed forms derived in the note (original
    %   work, not from a source): with c = cos(alpha) uniform on
    %   [cos(theta), 1],
    %     cross_1 (no clock)  = 1 / sqrt(n (1 - E[c^2]) / 2),
    %                           E[c^2] = (1 + c0 + c0^2) / 3, c0 = cos(theta)
    %                         ~ 2 / (theta sqrt(n)) for small theta
    %     radial (with clock) = sqrt(12) / ((1 - c0) sqrt(n))
    %                         ~ 4 sqrt(3) / (theta^2 sqrt(n)) for small theta
    %
    %   n_sat      satellites in view (>= 5)
    %   theta_deg  1-by-M cone half-angles [deg]
    %   n_draws    random draws per half-angle for the filled cone
    %   seed       random-number seed (the draws are reproducible)
    %   sweep      struct of 1-by-M rows: theta_deg; filled_* and ring_*
    %              fields cross (rss of both cross-track DOPs, no clock),
    %              cross_clock, radial (no clock), radial_clock;
    %              closed-form cross_1_formula and radial_clock_formula.
    arguments
        n_sat (1, 1) double {mustBeInteger, mustBeGreaterThanOrEqual(n_sat, 5)}
        theta_deg (1, :) double {mustBePositive}
        n_draws (1, 1) double {mustBeInteger, mustBePositive} = 2000
        seed (1, 1) double = 1
    end

    stream = RandStream('mt19937ar', 'Seed', seed);
    n_theta = numel(theta_deg);
    fields = ["cross", "cross_clock", "radial", "radial_clock"];
    for name = fields
        sweep.("filled_" + name) = NaN(1, n_theta);
        sweep.("ring_" + name) = NaN(1, n_theta);
    end
    sweep.theta_deg = theta_deg;

    for m = 1:n_theta
        c0 = cosd(theta_deg(m));

        % Filled cone: cos(alpha) uniform on [c0, 1] is uniform in solid angle.
        draws = NaN(n_draws, numel(fields));
        for d = 1:n_draws
            cos_alpha = c0 + (1 - c0) * rand(stream, n_sat, 1);
            azimuth = 2 * pi * rand(stream, n_sat, 1);
            draws(d, :) = coneDops(cos_alpha, azimuth);
        end
        medians = median(draws, 1, 'omitnan');

        % Ring on the cone edge plus one satellite on the axis.
        azimuth = 2 * pi * (0:n_sat - 2)' / (n_sat - 1);
        ring = coneDops([repmat(c0, n_sat - 1, 1); 1], [azimuth; 0]);

        for f = 1:numel(fields)
            sweep.("filled_" + fields(f))(m) = medians(f);
            sweep.("ring_" + fields(f))(m) = ring(f);
        end
    end

    % Closed forms (original): expected normal matrix of the filled cone.
    c0 = cosd(theta_deg);
    mean_c2 = (1 + c0 + c0.^2) / 3;
    sweep.cross_1_formula = 1 ./ sqrt(n_sat * (1 - mean_c2) / 2);
    sweep.radial_clock_formula = sqrt(12) ./ ((1 - c0) * sqrt(n_sat));
end

function values = coneDops(cos_alpha, azimuth)
    % [cross, cross_clock, radial, radial_clock] for lines of sight about -e_r.
    sin_alpha = sqrt(1 - cos_alpha.^2);
    lines_of_sight = [-cos_alpha, sin_alpha .* cos(azimuth), sin_alpha .* sin(azimuth)];
    no_clock = lunarPntDopSupport.dopMetrics(lines_of_sight);
    clock_column = ones(numel(cos_alpha), 1);
    with_clock = lunarPntDopSupport.dopMetrics(lines_of_sight, clock_column);
    values = [no_clock.cross, with_clock.cross, no_clock.radial, with_clock.radial];
end
