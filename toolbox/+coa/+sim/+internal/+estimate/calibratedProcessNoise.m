% Copyright (c) 2026 Andrew Binder

function noise = calibratedProcessNoise(config)
    % CALIBRATEDPROCESSNOISE Process-noise PSDs calibrated to the four-hour case.
    %   noise = coa.sim.internal.estimate.calibratedProcessNoise(config)
    % Physical units are m^2/s^3; convert to fixed-scaled solver units.
    % The constants come from the model-mismatch calibration in the cited
    % equations; recalibrate them if the scenario changes.
    %   Implements eq:pf-psd-scaling, eq:pf-mismatch-combinations,
    %   eq:pf-mismatch-rms-tether, eq:pf-mismatch-rms-body, eq:pf-calibrated-psd
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        config (1, 1) coa.sim.ScenarioConfig
    end

    % An acceleration PSD has units L^2/T^3; m -> km is the factor 1000.
    scale = config.time_scale^3 / (1000 * config.length_scale)^2;
    noise = struct('tension_psd', 5.05351136458e-7 * scale, ...
                   'transverse_psd', 4.23983572528e-10 * scale, ...
                   'body_3_acceleration_psd', 2.9859779473e-6 * scale, ...
                   'common_acceleration_psd', 1.21667263907e-6 * scale);
end
