% Copyright (c) 2026 Andrew Binder

function psd = calibrateProcessNoise(config, parameters, scenario, model)
    % CALIBRATEPROCESSNOISE Process-noise PSDs from a free-body model's mismatch.
    %   psd = tetherFilterSupport.calibrateProcessNoise(config, parameters, ...
    %       scenario, model)
    % compares model with the ephemeris free-body acceleration along the
    % truth and returns the effective white-noise PSDs in m^2/s^3, a struct
    % with fields tension_psd, transverse_psd, body_3_acceleration_psd and
    % common_acceleration_psd. parameters is coa.sim.prepareEphemeris output
    % and scenario is coa.sim.propagateScenario output. model(time, state)
    % returns d^2(rho)/dt^2 of one 6x1 pulsating state at solver time.
    %   Implements eq:pf-mismatch-combinations, eq:pf-mismatch-rms-tether,
    %   eq:pf-mismatch-rms-body, eq:pf-calibrated-psd
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        config (1, 1) coa.sim.ScenarioConfig
        parameters (1, 1) struct
        scenario (1, 1) struct
        model (1, 1) function_handle
    end
    sample_spacing_s = 30;
    % One revolution of the default tether: the mismatch counts as white
    % noise with the energy it has over this interval.
    averaging_interval_s = 3300;

    interval_count = max(1, round(config.duration_s / sample_spacing_s));
    time = linspace(0, config.duration, interval_count + 1);
    truth = deval(scenario.truth_solution, time);

    % Squared mismatch of each channel [(m/s^2)^2]: per axis for the vector
    % channels, which have two (transverse) or three axes.
    eta = config.mass_2_fraction;
    squared = zeros(4, numel(time));
    for k = 1:numel(time)
        mismatch = freeBodyMismatch(time(k), truth(:, k), config, parameters, model);
        relative = mismatch(:, 2) - mismatch(:, 1);
        common = (1 - eta) * mismatch(:, 1) + eta * mismatch(:, 2);

        separation = truth(coa.util.positionRows(2), k) - ...
                     truth(coa.util.positionRows(1), k);
        direction = separation / norm(separation);
        radial = dot(direction, relative);
        transverse = relative - radial * direction;
        squared(:, k) = [radial^2; norm(transverse)^2 / 2; ...
                         norm(mismatch(:, 3))^2 / 3; norm(common)^2 / 3];
    end
    mean_square = trapz(time, squared, 2) / time(end);

    % The two tether channels push the endpoints apart by gamma times their
    % input, so their PSDs carry 1 / gamma^2.
    gamma = 1 / (1 - eta) + 1 / eta;
    channel_psd = averaging_interval_s * mean_square ./ [gamma^2; gamma^2; 1; 1];
    psd = struct('tension_psd', channel_psd(1), ...
                 'transverse_psd', channel_psd(2), ...
                 'body_3_acceleration_psd', channel_psd(3), ...
                 'common_acceleration_psd', channel_psd(4));
end

function mismatch = freeBodyMismatch(time, state, config, parameters, model)
    % Ephemeris minus model rotating acceleration of each body [3x3, m/s^2].
    % At one state the maps differ only by d^2(rho)/dt^2, which the
    % separation scales to a length.
    frame = coa.frame.scales(time, parameters);
    to_physical = frame.separation * coa.util.metersPerKilometer() * ...
                  config.length_scale / config.time_scale^2;
    mismatch = zeros(3, 3);
    for body = 1:3
        body_state = state(coa.util.bodyRows(body));
        ephemeris = coa.orbit.ephemerisPulsatingAcceleration(time, body_state, ...
                                                             parameters);
        mismatch(:, body) = to_physical * (ephemeris - model(time, body_state));
    end
end
