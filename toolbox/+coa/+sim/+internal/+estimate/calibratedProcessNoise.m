% Copyright (c) 2026 Andrew Binder

function noise = calibratedProcessNoise(config)
    % CALIBRATEDPROCESSNOISE Process-noise PSDs calibrated to the four-hour case.
    %   noise = coa.sim.internal.estimate.calibratedProcessNoise(config)
    % returns fixed-scaled solver-unit PSDs, one set for every start time.
    % The payload and common channels are the largest model mismatch over five
    % start times that experiments/tether_filter/tetherNoiseCalibration prints;
    % the two tether channels are a floor. Rerun that script and update the
    % numbers if the filter's model or the scenario changes.
    %   Implements eq:pf-psd-scaling and eq:pf-tether-noise-floor
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end

    % Largest calibrated PSDs over the start times [m^2/s^3].
    payload_psd = 7.0479344e-7;
    common_psd = 7.0816722e-7;

    % The tether channels calibrate to about 1e-14, which leaves the predicted
    % relative motion almost certain and the covariance nearly singular: the
    % first update is then inconsistent. They are floored at this fraction of
    % the PSDs [m^2/s^3] calibrated for the CR3BP in Kepler time.
    tether_floor_fraction = 1 / 100;
    cr3bp_tension_psd = 5.05351136458e-7;
    cr3bp_transverse_psd = 4.23983572528e-10;

    % An acceleration PSD has units L^2/T^3; length_scale is in km.
    length_scale_m = coa.util.metersPerKilometer() * config.length_scale;
    scale = config.time_scale^3 / length_scale_m^2;
    tether_scale = tether_floor_fraction * scale;
    noise = struct('tension_psd', cr3bp_tension_psd * tether_scale, ...
                   'transverse_psd', cr3bp_transverse_psd * tether_scale, ...
                   'body_3_acceleration_psd', payload_psd * scale, ...
                   'common_acceleration_psd', common_psd * scale);
end
