% Copyright (c) 2026 Andrew Binder

function result = runGnssCheck(options, gnss)
    % RUNGNSSCHECK Multi-GNSS link-budget visibility and DOP at Earth-Moon L1.
    %   result = lunarPntDopSupport.runGnssCheck(options, gnss) uses the
    %   geometry of runCheck (user at L1, Earth circling the Moon, Earth
    %   equator tilted by options.gps_tilt_deg) with the five SSV
    %   constellations of gnss = lunarPntDopSupport.gnssOptions(). A GNSS
    %   satellite counts as tracked when its line of sight clears the Earth
    %   and its link-budget C/N0 (lunarPntDopSupport.gnssCn0) reaches the
    %   threshold. Lunar satellites use the absolute cutoffs of runCheck.
    %
    %   result.n_visible(p, h, s, k)  tracked satellites of system s
    %   result.n_sidelobe(p, h, s, k) of those, beyond the reference angle
    %   result.gnss_cases.<case>.<metric>(p, h, k)
    %       gps_clock  GPS only, one receiver clock
    %       gnss_clock all systems, one clock (inter-system offsets known)
    %       gnss_isb   all systems, clock plus one offset per further system
    %                  in view
    %   result.combined_cases.<case>.<metric>(c, j, p, h, k)
    %       combined_clock, combined_isb: lunar constellation c at lunar
    %       cutoff j plus all GNSS (the lunar system is one more system)
    %   with p the pattern, h the C/N0 threshold and k the sample; metrics
    %   radial, cross, pdop, gdop, n.
    arguments
        options (1, 1) struct
        gnss (1, 1) struct
    end

    t = 0:options.sample_step_s:options.duration_s;
    n_t = numel(t);
    n_pat = numel(gnss.patterns);
    thresholds = gnss.cn0_thresholds_dbhz;
    n_thr = numel(thresholds);
    n_sys = numel(gnss.systems);
    n_const = numel(options.constellations);
    lunar_cuts = options.lunar_cutoffs_deg;
    n_cut = numel(lunar_cuts);
    moon_limit_km = options.r_moon_km + options.moon_graze_km;
    gnss.earth_radius_km = options.r_earth_km + options.earth_graze_km;

    metric_names = ["radial", "cross", "pdop", "gdop", "n"];
    gnss_names = ["gps_clock", "gnss_clock", "gnss_isb"];
    combined_names = ["combined_clock", "combined_isb"];
    for name = gnss_names
        for metric = metric_names
            gnss_cases.(name).(metric) = NaN(n_pat, n_thr, n_t);
        end
    end
    for name = combined_names
        for metric = metric_names
            combined_cases.(name).(metric) = NaN(n_const, n_cut, n_pat, n_thr, n_t);
        end
    end
    n_visible = zeros(n_pat, n_thr, n_sys, n_t);
    n_sidelobe = zeros(n_pat, n_thr, n_sys, n_t);

    % Geometry shared with runCheck.
    angle = 2 * pi * t / options.sidereal_month_s;
    earth = options.distance_km * [cos(angle); sin(angle); zeros(1, n_t)];
    users = options.l1_gamma * earth;
    tilt = options.gps_tilt_deg;
    rx = [1, 0, 0; 0, cosd(tilt), -sind(tilt); 0, sind(tilt), cosd(tilt)];
    gnss_earth = cell(1, n_sys);
    for s = 1:n_sys
        gnss_earth{s} = lunarPntDopSupport.keplerPositions(gnss.systems(s).elements, ...
                                                           options.mu_earth, t);
    end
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

        % Lunar lines of sight for every constellation and cutoff.
        lunar_los = cell(n_const, n_cut);
        for c = 1:n_const
            sats = lunar_positions{c}(:, :, k);
            for j = 1:n_cut
                keep = ...
                    lunarPntDopSupport.visibleSatellites(sats, user, zeros(3, 1), ...
                                                         moon_limit_km, lunar_cuts(j));
                lunar_los{c, j} = losLocal(sats(:, keep), user, local);
            end
        end

        % GNSS C/N0 and off-boresight angle, per system and pattern.
        for p = 1:n_pat
            cn0 = cell(1, n_sys);
            los = cell(1, n_sys);
            side = cell(1, n_sys);
            for s = 1:n_sys
                sats = earth(:, k) + rx * gnss_earth{s}(:, :, k);
                [level, off_deg, is_clear] = ...
                    lunarPntDopSupport.gnssCn0(sats, earth(:, k), user, ...
                                               gnss.systems(s), gnss.patterns(p), gnss);
                level(~is_clear) = -Inf;
                cn0{s} = level;
                los{s} = losLocal(sats, user, local);
                side{s} = off_deg > gnss.systems(s).reference_deg(:)';
            end

            for h = 1:n_thr
                los_all = zeros(0, 3);
                system_id = zeros(0, 1);
                for s = 1:n_sys
                    tracked = cn0{s} >= thresholds(h);
                    n_visible(p, h, s, k) = nnz(tracked);
                    n_sidelobe(p, h, s, k) = nnz(tracked & side{s});
                    los_all = [los_all; los{s}(tracked, :)]; %#ok<AGROW>
                    system_id = [system_id; repmat(s, nnz(tracked), 1)]; %#ok<AGROW>
                end
                is_gps = system_id == 1;
                geometry = {los_all(is_gps, :), los_all, los_all};
                clocks = {ones(nnz(is_gps), 1), ones(numel(system_id), 1), ...
                          systemClocks(system_id)};
                for q = 1:numel(gnss_names)
                    metrics = lunarPntDopSupport.dopMetrics(geometry{q}, clocks{q});
                    gnss_cases = store(gnss_cases, gnss_names(q), metric_names, ...
                                       metrics, {p, h, k});
                end

                for c = 1:n_const
                    for j = 1:n_cut
                        n_l = size(lunar_los{c, j}, 1);
                        both = [lunar_los{c, j}; los_all];
                        ids = [zeros(n_l, 1); system_id];
                        clocks = {ones(numel(ids), 1), systemClocks(ids)};
                        for q = 1:numel(combined_names)
                            metrics = lunarPntDopSupport.dopMetrics(both, clocks{q});
                            combined_cases = store(combined_cases, ...
                                                   combined_names(q), metric_names, ...
                                                   metrics, {c, j, p, h, k});
                        end
                    end
                end
            end
        end
    end

    result.t_s = t;
    result.gnss = gnss;
    result.n_visible = n_visible;
    result.n_sidelobe = n_sidelobe;
    result.gnss_cases = gnss_cases;
    result.combined_cases = combined_cases;
    result.gnss_names = gnss_names;
    result.combined_names = combined_names;
end

function clocks = systemClocks(system_id)
    % Receiver clock column plus one offset column per further system in
    % view (the first system present is the time reference).
    if isempty(system_id)
        clocks = zeros(0, 1);
        return
    end
    present = unique(system_id)';
    clocks = [ones(numel(system_id), 1), double(system_id == present(2:end))];
end

function cases = store(cases, name, metric_names, metrics, index)
    for metric = metric_names
        cases.(name).(metric)(index{:}) = metrics.(metric);
    end
end

function los = losLocal(sats, user, local)
    % Unit lines of sight from the user, in local axes, N-by-3.
    delta = sats - user;
    los = (local * (delta ./ vecnorm(delta)))';
end
