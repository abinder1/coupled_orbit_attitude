% Copyright (c) 2026 Andrew Binder

function options = dopOptions()
    % DOPOPTIONS Settings, with sources, for the L1 lunar-PNT DOP check.
    %   options = lunarPntDopSupport.dopOptions() returns the constellations,
    %   the GPS reference constellation, the visibility cutoffs, the
    %   sampling, and the plot settings. Every number is sourced or marked
    %   ASSUMED; the full citations are in
    %   docs/notes/lunar_pnt_sidelobe_sources.md.
    %
    %   Lunar constellation elements are taken in a Moon-centred frame whose
    %   equator is the lunar equator at epoch (each source's own frame).
    %   ASSUMED: that equator is placed in the Moon's orbit plane (they differ
    %   by about 6.7 deg), and the epoch phase relative to the Earth
    %   direction is arbitrary: one sidereal month of sampling sweeps it.

    % Physical constants.
    options.mu_earth = 398600.4418;   % km^3/s^2, WGS 84 / IERS
    options.mu_moon = 4902.800066;    % km^3/s^2, DE440 (Park et al. 2021)
    options.r_earth_km = 6378.137;    % WGS 84 equatorial radius
    options.r_moon_km = 1737.4;       % IAU mean radius (Archinal et al. 2011)
    options.distance_km = 384400;     % coa.sim.ScenarioConfig.length_scale
    options.sidereal_month_s = 27.321661 * 86400;
    options.l1_gamma = l1Gamma(options.mu_moon / (options.mu_moon + options.mu_earth));

    % Occultation margins: lines of sight must clear these grazing heights.
    options.moon_graze_km = 50;       % Sabatini & Palmerini (2024), Sec. 2
    options.earth_graze_km = 100;     % ASSUMED (ionosphere grazing margin)

    % Lunar constellations.
    % 1. Moonlight-like 24 h ELFO: Sesta et al. (2025), NAVIGATION 72(2),
    %    navi.701, Table 1 ("in line with the parameters used for the
    %    Moonlight project"). Two planes; read as satellites 1-2 in plane 1
    %    (TA 0, 118 deg) and 3-4 in plane 2 (TA 0, 123.42 deg).
    moonlight = elementSet(9750.73, 0.6383, [52.12; 52.12; 55.20; 55.20], ...
                           [354.89; 354.89; 184.35; 184.35], ...
                           [98.10; 98.10; 82.21; 82.21], [0; 118; 0; 123.42]);

    % 2. 12 h ELFO, JAXA LNSS concept (8 satellites in two ELFO planes):
    %    Bhamidipati et al. (2023), NAVIGATION 70(4), navi.613, Table 1,
    %    case A (mean anomalies given directly).
    [raan, mean_anomaly] = ndgrid([0, 180], [0, 90, 180, 270]);
    elfo12.a = repmat(6143, 8, 1);
    elfo12.e = repmat(0.6, 8, 1);
    elfo12.i_deg = repmat(51.7, 8, 1);
    elfo12.raan_deg = raan(:);
    elfo12.argp_deg = repmat(90, 8, 1);
    elfo12.m0_deg = mean_anomaly(:);

    % 3. NASA LCRNS reference constellation 3.1: Ryden & Volle (2025), NTRS
    %    20250002698, Table 1 (Moon PA frame, epoch 2027-03-01 UTC).
    lcrns = elementSet([11315.936501; 11317.948675; 11305.413654; 11326.302154; ...
                        11307.882863], 0.691982, ...
                       [59.373229; 58.951732; 52.733096; 52.513419; 56.310396], ...
                       [321.019197; 320.997768; 81.148790; 81.138818; 204.889626], ...
                       [92.494031; 92.505016; 92.062891; 92.068945; 85.444071], ...
                       [0; 180; 140.049207; 195.992393; 164.007607]);

    names = {"Moonlight-like 24 h", "LNSS-concept 12 h", "LCRNS ref 3.1"};
    sources = {"Sesta et al. 2025, navi.701, Table 1", ...
               "Bhamidipati et al. 2023, navi.613, Table 1 case A", ...
               "Ryden & Volle 2025, NTRS 20250002698, Table 1"};
    elements = {moonlight, elfo12, lcrns};
    periods = cellfun(@(el) period(el, options.mu_moon), elements, ...
                      'UniformOutput', false);
    options.constellations = struct('name', names, 'source', sources, ...
                                    'elements', elements, 'period_s', periods);

    % GPS baseline 24-slot constellation: SPS Performance Standard, 5th ed.
    % (2020), Tables 3.2-1 and 3.2-3 (a = 26,559.8 km, e = 0, i = 55 deg;
    % argument of latitude used as mean anomaly for the circular orbits).
    options.gps.elements.a = repmat(26559.8, 24, 1);
    options.gps.elements.e = zeros(24, 1);
    options.gps.elements.i_deg = repmat(55, 24, 1);
    options.gps.elements.raan_deg = repelem([288.85; 348.85; 48.85; 108.85; ...
                                             168.85; 228.85], 4);
    options.gps.elements.argp_deg = zeros(24, 1);
    options.gps.elements.m0_deg = [239.54; 133.20; 343.09; 13.22; 52.37; 144.75; ...
                                   281.39; 175.79; 83.29; 343.21; 311.08; 212.97; ...
                                   106.64; 236.86; 6.57; 138.77; 168.46; 274.01; ...
                                   37.48; 305.10; 210.30; 316.64; 76.62; 106.76];
    options.gps.source = "GPS SPS PS 5th ed. (2020), Tables 3.2-1, 3.2-3";
    % ASSUMED: Earth's equator tilted from the Moon's orbit plane by the
    % obliquity (the true angle varies 18.3-28.6 deg over 18.6 years).
    options.gps_tilt_deg = 23.44;

    % Transmit cutoffs (absolute off-boresight angle, boresight at the body
    % center). Lunar: 15 deg (Sabatini & Palmerini 2024 cone) and 30 deg
    % (Grenier et al. 2022, 0 dBi within 30 deg) are published proxies;
    % 45, 60, 90 and 180 deg (no cutoff) are ASSUMED. No provider has
    % published a transmit pattern.
    options.lunar_cutoffs_deg = [15, 30, 45, 60, 90, 180];
    % GPS: 23.5 deg is the L1 SSV reference angle (ICG SSV booklet 2021,
    % Table A1; Donaldson et al. 2020); 40, 60 and 90 deg add sidelobes and
    % are ASSUMED (link closure not modelled).
    options.gps_cutoffs_deg = [23.5, 40, 60, 90];
    options.gps_cutoff_source = "23.5 deg: SSV L1 reference angle (ICG 2021); " + ...
                                "larger values ASSUMED sidelobe reach.";
    options.baseline.lunar_cutoff = 2;   % 30 deg
    options.baseline.gps_cutoff = 1;     % 23.5 deg
    % Lunar cutoffs at which the report tabulates the GPS-cutoff sweep.
    options.report_gps_sweep_lunar_cutoffs_deg = [90, 180];
    % Lunar cutoff whose samples go on the heuristics figure (180 deg: no
    % cutoff, occultation only), since at 15-45 deg too few are in view.
    options.heuristic_lunar_cutoff = 6;
    % Cutoffs for the in_view and dop_time figures: the best case (no lunar
    % cutoff, GPS sidelobes to 90 deg), since the sourced cutoffs give no fix.
    options.timeseries = struct('lunar_cutoff', 6, 'gps_cutoff', 4);

    % Sampling: one sidereal month covers every constellation period and
    % every Earth direction relative to the orbit planes.
    options.sample_step_s = 600;
    options.duration_s = options.sidereal_month_s;
    options.plot_window_days = 3;

    % Idealized cone sweep (coneSweep).
    theta_deg = logspace(log10(0.5), log10(60), 25);
    options.cone_sweep = struct('n_sat', 6, 'theta_deg', theta_deg, ...
                                'n_draws', 2000, 'seed', 1, 'slope_max_deg', 10);

    options.plot_modes = struct('sky', 'save', 'in_view', 'save', 'dop_time', ...
                                'save', 'cutoff_sweep', 'save', 'heuristics', 'save');

    experiment_folder = fileparts(fileparts(mfilename('fullpath')));
    root = fileparts(fileparts(experiment_folder));
    timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    options.output_folder = fullfile(root, 'runs', 'lunar_pnt_dop', timestamp);
end

function elements = elementSet(a, e, i_deg, raan_deg, argp_deg, ta_deg)
    % Element struct with true anomaly converted to mean anomaly.
    n = numel(ta_deg);
    elements.a = a(:) .* ones(n, 1);
    elements.e = e(:) .* ones(n, 1);
    elements.i_deg = i_deg(:);
    elements.raan_deg = raan_deg(:);
    elements.argp_deg = argp_deg(:);
    ratio = sqrt((1 - elements.e) ./ (1 + elements.e));
    eccentric = 2 * atan(ratio .* tand(ta_deg(:) / 2));
    elements.m0_deg = mod(rad2deg(eccentric - elements.e .* sin(eccentric)), 360);
end

function seconds = period(elements, mu)
    seconds = 2 * pi * sqrt(max(elements.a)^3 / mu);
end

function gamma = l1Gamma(mu)
    % Distance of L1 from the Moon in units of the Earth-Moon distance:
    % root of the CR3BP collinear-point quintic (Szebehely 1967).
    quintic = @(g) g.^5 - (3 - mu) * g.^4 + (3 - 2 * mu) * g.^3 - mu * g.^2 + ...
        2 * mu * g - mu;
    gamma = fzero(quintic, [0.05, 0.3]);
end
