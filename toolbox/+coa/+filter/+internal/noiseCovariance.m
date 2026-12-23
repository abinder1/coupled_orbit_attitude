% Copyright (c) 2026 Andrew Binder

function covariance = noiseCovariance(direction, eta, process_noise)
    % NOISECOVARIANCE Process noise from the tether's direction, unchecked.
    %   covariance = coa.filter.internal.noiseCovariance(direction, eta, ...
    %       process_noise)
    % is coa.filter.processNoise, which documents eta, process_noise and the
    % 18x18 covariance, for callers that run it at every ODE step. direction
    % is the 3x1 unit vector from body 1 to body 2.
    %   Implements eq:pf-noise-tether-inputs, eq:pf-noise-common-inputs,
    %   eq:pf-fixed-scale-diffusion, eq:pf-noise-psd
    %   (docs/derivations/pulsating_filter.tex).

    % An internal tether force F gives body 1 F / m1 and body 2 -F / m2; with
    % unit total mass, m1 = 1 - eta and m2 = eta. The force noise is
    % tension_psd along the tether and transverse_psd across it.
    along = direction * direction';
    force = process_noise.tension_psd * along + ...
            process_noise.transverse_psd * (eye(3) - along);

    % Common noise is the same acceleration on both tether endpoints, and the
    % payload noise acts on body 3 alone.
    common = process_noise.common_acceleration_psd * eye(3);
    body_1 = force / (1 - eta)^2 + common;
    body_2 = force / eta^2 + common;
    cross = common - force / (eta * (1 - eta));
    payload = process_noise.body_3_acceleration_psd * eye(3);

    % Noise enters the velocity rows only.
    apart = zeros(3);
    covariance = [zeros(9, 18); ...
                  zeros(3, 9), body_1, cross, apart; ...
                  zeros(3, 9), cross, body_2, apart; ...
                  zeros(3, 9), apart, apart, payload];
end
