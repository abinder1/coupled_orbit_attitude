% Copyright (c) 2026 Andrew Binder

function result = runCheck(options)
    % RUNCHECK Sample lunar-PNT and GPS geometry from Earth-Moon L1 and its DOP.
    %   result = lunarPntDopSupport.runCheck(options) places a user at the
    %   CR3BP L1 point, propagates each lunar constellation and the GPS
    %   reference constellation (two-body), applies occultation and transmit
    %   cutoffs, and computes snapshot DOP at every sample for each lunar
    %   cutoff and GPS cutoff (both absolute off-boresight angles). options is
    %   lunarPntDopSupport.dopOptions().
    %
    %   Geometry (assumptions, stated in the report):
    %     - Moon-centered inertial frame with +z normal to the Moon's orbit;
    %       the Earth circles the Moon at distance D and sidereal rate. The
    %       lunar constellations' elements are taken in this frame (lunar
    %       equator approximated by the orbit plane).
    %     - The user sits at gamma * D toward the Earth (CR3BP L1).
    %     - GPS elements are Earth-equatorial; the equator is tilted by
    %       options.gps_tilt_deg about the Moon-frame x axis.
    %     - Local axes: e_r from the Moon to the user, e_t1 = z x e_r (in the
    %       orbit plane), e_t2 = e_r x e_t1 (orbit normal).
    %
    %   result.cases.<case> holds radial, cross_1, cross_2, cross, pdop, gdop
    %   and n as arrays [constellation, lunar cutoff, GPS cutoff, sample];
    %   cases are lunar, lunar_clock, gps_clock, combined, combined_clock
    %   (one receiver clock) and combined_offset (clock plus inter-system
    %   time offset, the offset dropped when one system has no satellite in
    %   view). result.theta_max_deg is the largest angle of a visible
    %   lunar line of sight from the user-to-Moon axis.
    arguments
        options (1, 1) struct
    end

    t = 0:options.sample_step_s:options.duration_s;
    n_t = numel(t);
    n_const = numel(options.constellations);
    lunar_cuts = options.lunar_cutoffs_deg;
    gps_cuts = options.gps_cutoffs_deg;
    shape = [n_const, numel(lunar_cuts), numel(gps_cuts), n_t];

    case_names = ["lunar", "lunar_clock", "gps_clock", "combined", ...
                  "combined_clock", "combined_offset"];
    metric_names = ["radial", "cross_1", "cross_2", "cross", "pdop", "gdop", "n"];
    for name = case_names
        for metric = metric_names
            cases.(name).(metric) = NaN(shape);
        end
    end
    theta_max_deg = NaN(shape(1), shape(2), n_t);

    % Earth about the Moon, the user at L1, and the local axes, per sample.
    angle = 2 * pi * t / options.sidereal_month_s;
    earth = options.distance_km * [cos(angle); sin(angle); zeros(1, n_t)];
    users = options.l1_gamma * earth;

    % GPS in the Moon frame: Earth-centered positions tilted, then offset.
    tilt = options.gps_tilt_deg;
    rx = [1, 0, 0; 0, cosd(tilt), -sind(tilt); 0, sind(tilt), cosd(tilt)];
    gps_earth = lunarPntDopSupport.keplerPositions(options.gps.elements, ...
                                                   options.mu_earth, t);
    n_gps = size(gps_earth, 2);
    earth_limit_km = options.r_earth_km + options.earth_graze_km;
    moon_limit_km = options.r_moon_km + options.moon_graze_km;

    lunar_positions = cell(1, n_const);
    for c = 1:n_const
        elements = options.constellations(c).elements;
        lunar_positions{c} = ...
            lunarPntDopSupport.keplerPositions(elements, options.mu_moon, t);
    end

    for k = 1:n_t
        user = users(:, k);
        e_r = user / norm(user);
        e_t1 = cross([0; 0; 1], e_r);
        e_t1 = e_t1 / norm(e_t1);
        local = [e_r, e_t1, cross(e_r, e_t1)]';

        % GPS visibility for each absolute cutoff (Earth occultation with a
        % grazing margin; boresight at the Earth center).
        gps_sats = earth(:, k) + rx * gps_earth(:, :, k);
        gps_los = losLocal(gps_sats, user, local);
        gps_visible = false(numel(gps_cuts), n_gps);
        for g = 1:numel(gps_cuts)
            gps_visible(g, :) = ...
                lunarPntDopSupport.visibleSatellites(gps_sats, user, earth(:, k), ...
                                                     earth_limit_km, gps_cuts(g));
        end

        for c = 1:n_const
            lunar_sats = lunar_positions{c}(:, :, k);
            lunar_los = losLocal(lunar_sats, user, local);
            for j = 1:numel(lunar_cuts)
                lunar_visible = ...
                    lunarPntDopSupport.visibleSatellites(lunar_sats, user, ...
                                                         zeros(3, 1), moon_limit_km, ...
                                                         lunar_cuts(j));
                los_l = lunar_los(lunar_visible, :);
                if ~isempty(los_l)
                    theta_max_deg(c, j, k) = max(acosd(min(-los_l(:, 1), 1)));
                end
                n_l = size(los_l, 1);

                for g = 1:numel(gps_cuts)
                    los_g = gps_los(gps_visible(g, :), :);
                    n_g = size(los_g, 1);
                    both = [los_l; los_g];
                    % The inter-system offset is a state only while both
                    % systems are in view; with one system it is not
                    % observable and the fix uses the receiver clock alone.
                    offset = [ones(n_l + n_g, 1), [zeros(n_l, 1); ones(n_g, 1)]];
                    if n_l == 0 || n_g == 0
                        offset = ones(n_l + n_g, 1);
                    end
                    clocks = {zeros(n_l, 0), ones(n_l, 1), ones(n_g, 1), ...
                              zeros(n_l + n_g, 0), ones(n_l + n_g, 1), offset};
                    geometry = {los_l, los_l, los_g, both, both, both};
                    for q = 1:numel(case_names)
                        metrics = lunarPntDopSupport.dopMetrics(geometry{q}, clocks{q});
                        for metric = metric_names
                            cases.(case_names(q)).(metric)(c, j, g, k) = ...
                                metrics.(metric);
                        end
                    end
                end
            end
        end
    end

    result.options = options;
    result.t_s = t;
    result.cases = cases;
    result.case_names = case_names;
    result.theta_max_deg = theta_max_deg;
    result.sky = skySamples(options, lunar_positions, users, t);
end

function los = losLocal(sats, user, local)
    % Unit lines of sight from the user, in local axes, N-by-3.
    delta = sats - user;
    los = (local * (delta ./ vecnorm(delta)))';
end

function sky = skySamples(options, lunar_positions, users, t)
    % Angular offsets of every lunar satellite from the user-to-Moon axis
    % over the first constellation period, for the sky-view figure:
    % sky(c).angle_deg is 2-by-N-by-K (e_t1, e_t2 components, small-angle),
    % sky(c).visible N-by-K at the baseline lunar cutoff.
    cut = options.lunar_cutoffs_deg(options.baseline.lunar_cutoff);
    moon_limit_km = options.r_moon_km + options.moon_graze_km;
    for c = 1:numel(lunar_positions)
        keep = t <= options.constellations(c).period_s;
        positions = lunar_positions{c}(:, :, keep);
        n_sat = size(positions, 2);
        n_keep = nnz(keep);
        sky(c).angle_deg = NaN(2, n_sat, n_keep); %#ok<AGROW>
        sky(c).visible = false(n_sat, n_keep); %#ok<AGROW>
        sky(c).name = options.constellations(c).name; %#ok<AGROW>
        for k = 1:n_keep
            user = users(:, k);
            e_r = user / norm(user);
            e_t1 = cross([0; 0; 1], e_r);
            e_t1 = e_t1 / norm(e_t1);
            local = [e_r, e_t1, cross(e_r, e_t1)]';
            los = losLocal(positions(:, :, k), user, local);
            sky(c).angle_deg(:, :, k) = atan2d(los(:, 2:3)', -los(:, 1)');
            sky(c).visible(:, k) = ...
                lunarPntDopSupport.visibleSatellites(positions(:, :, k), user, ...
                                                     zeros(3, 1), moon_limit_km, cut)';
        end
        half_angle_deg = asind(options.r_moon_km / norm(users(:, 1)));
        sky(c).moon_half_angle_deg = half_angle_deg; %#ok<AGROW>
    end
end
