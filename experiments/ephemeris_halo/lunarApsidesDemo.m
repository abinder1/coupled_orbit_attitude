% Copyright (c) 2026 Andrew Binder

function result = lunarApsidesDemo()
    % LUNARAPSIDESDEMO Visualize apsides of a synthetic eccentric ellipse.
    %   result = lunarApsidesDemo() scans an analytic ellipse and plots the
    %   radial signal, separation and detected points against exact apsides.
    %   This illustration is not a real ephemeris or a Kepler-time model.
    %   Figures follow plot_modes below; saved ones go to runs/ephemeris_halo/.
    %   Clears its local workspace and command window and closes figures.
    clear;
    clc;
    close('all');

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(root, 'toolbox'));
    % Each figure is "off", "show" (on screen), "save" (to file, hidden) or "both".
    options.plot_modes = struct('apsides', "show");
    options.output_folder = coa.figures.outputFolder("ephemeris_halo");
    coa.figures.checkModes(options.plot_modes, fieldnames(options.plot_modes));

    % Times are in days (time scale one day in seconds); perigee at the epoch, apogee
    % half a period later.
    period = 10.3;
    epoch = 0.73;
    eccentricity = 0.2;
    parameters.ephemeris = ...
        struct('moon', @(t) ellipseMoon(t, period, epoch, eccentricity), ...
               'scales', struct('time', coa.util.secondsPerDay()));

    window = [0, 23];
    fprintf('Scanning the synthetic ellipse with a half-day grid...\n');
    [perigee, apogee] = coa.frame.lunarApsides(parameters, window);
    expected_perigee = epoch + (0:2) * period;
    expected_apogee = epoch + (0.5:1:1.5) * period;
    if numel(perigee) ~= numel(expected_perigee) || ...
            numel(apogee) ~= numel(expected_apogee)
        error('lunarApsidesDemo:UnexpectedApsides', ...
              'The detected apsis count differs from the analytic ellipse.');
    end

    error_max = max(abs([perigee - expected_perigee, apogee - expected_apogee]));
    fprintf('Detected %d perigees and %d apogees; maximum time error %.3g days.\n', ...
            numel(perigee), numel(apogee), error_max);
    plotApsides(parameters.ephemeris.moon, window, perigee, apogee, options);

    result = struct('perigee', perigee, 'apogee', apogee, ...
                    'maximum_time_error', error_max);
end

function relative = ellipseMoon(time, period, epoch, eccentricity)
    % Uniform eccentric-anomaly motion on an ellipse: R'*V vanishes at the axis ends,
    % but this is not Kepler timing.
    rate = 2 * pi / period;
    anomaly = rate * (time - epoch);
    minor = sqrt(1 - eccentricity^2);
    position = [cos(anomaly) - eccentricity; minor * sin(anomaly); 0];
    velocity = rate * [-sin(anomaly); minor * cos(anomaly); 0];
    acceleration = -rate^2 * [cos(anomaly); minor * sin(anomaly); 0];
    relative = [position, velocity, acceleration];
end

function plotApsides(moon_fn, window, perigee, apogee, options)
    % Orbit, separation and radial rate over the window, with detected and exact
    % apsides.
    if string(options.plot_modes.apsides) == "off"
        return
    end
    times = linspace(window(1), window(2), 800);
    separation = zeros(size(times));
    radial = zeros(size(times));
    positions = zeros(3, numel(times));
    for k = 1:numel(times)
        state = moon_fn(times(k));
        positions(:, k) = state(:, 1);
        separation(k) = norm(state(:, 1));
        radial(k) = state(:, 1).' * state(:, 2);
    end
    perigee_state = moon_fn(perigee(1));
    apogee_state = moon_fn(apogee(1));
    fig = coa.figures.create(options.plot_modes.apsides, ...
                             'Name', 'Synthetic lunar apsides', 'Color', 'w');
    layout = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(layout);
    plot(ax, positions(1, :), positions(2, :), 'k-', ...
         'DisplayName', 'Synthetic orbit');
    hold(ax, 'on');
    plot(ax, 0, 0, 'bo', 'DisplayName', 'Earth');
    plot(ax, perigee_state(1, 1), perigee_state(2, 1), 'rv', ...
         'DisplayName', 'Perigee');
    plot(ax, apogee_state(1, 1), apogee_state(2, 1), 'g^', ...
         'DisplayName', 'Apogee');
    axis(ax, 'equal');
    grid(ax, 'on');
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    title(ax, 'Synthetic ellipse');
    legend(ax, 'Location', 'best');
    ax = nexttile(layout);
    plot(ax, times, separation, 'k-');
    hold(ax, 'on');
    markEpochs(ax, perigee, apogee);
    grid(ax, 'on');
    xlabel(ax, 'Time (days)');
    ylabel(ax, 'Separation');
    title(ax, 'Distance extrema');
    ax = nexttile(layout);
    plot(ax, times, radial, 'k-');
    hold(ax, 'on');
    yline(ax, 0, 'k:');
    markEpochs(ax, perigee, apogee);
    grid(ax, 'on');
    xlabel(ax, 'Time (days)');
    ylabel(ax, 'R^T V');
    title(ax, 'Radial sign crossings');
    title(layout, 'Lunar apsides: analytic synthetic ephemeris');
    coa.figures.finish(fig, options, 'apsides');
end

function markEpochs(ax, perigee, apogee)
    % Vertical lines at the detected perigee and apogee times.
    for time = perigee
        xline(ax, time, 'r--');
    end
    for time = apogee
        xline(ax, time, 'g--');
    end
end
