% Copyright (c) 2026 Andrew Binder

function [q, sigma_m] = body3SteadySigma(scenario, options)
    % BODY3STEADYSIGMA Analytic steady-state position sigma of the free body.
    %   [q, sigma_m] = kalmanBucySupport.body3SteadySigma(scenario, options)
    %   treats each rotating axis of body 3 as a double integrator with
    %   acceleration PSD q and position-measurement PSD R_axis, whose steady
    %   Kalman-Bucy position variance is sqrt(2) q^(1/4) R_axis^(3/4).
    %     q        Body 3 acceleration PSD [m^2/s^3].
    %     sigma_m  1x3 position 1-sigma on rotating x, y, z [m].
    %   Gravity-gradient terms couple the axes, so this is approximate.
    arguments
        scenario (1, 1) struct
        options (1, 1) struct
    end

    meters = scenario.length_km * 1e3;
    q = scenario.config.process_noise.body_3_acceleration_psd * ...
        meters^2 / scenario.time_s^3;
    density = options.noise_sigma_m.^2 * options.noise_tau_s;
    sigma_m = sqrt(sqrt(2) * q^(1 / 4) * density.^(3 / 4));
end
