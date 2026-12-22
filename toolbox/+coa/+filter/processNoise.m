% Copyright (c) 2026 Andrew Binder

function [covariance, factor] = processNoise(state, eta, process_noise)
    % PROCESSNOISE Fixed-scale acceleration noise covariance.
    %   covariance = coa.filter.processNoise(state, eta, process_noise)
    % Returns the 18x18 G*Q*G' in positions-then-velocities ordering per
    % solver time, for the 18x1 state [r1; r2; r3; v1; v2; v3] and
    % eta = m2 / (m1 + m2). process_noise holds the required scalar PSDs
    % tension_psd (along the tether), transverse_psd (across it),
    % body_3_acceleration_psd and common_acceleration_psd (drives both tether
    % endpoints equally); set a PSD to 0 to turn its source off.
    % [covariance, factor] = coa.filter.processNoise(___) also returns an
    % 18x10 factor with covariance = factor * factor', each column a noise
    % shape times sqrt(PSD). The columns vary smoothly with the tether
    % direction, so they suit simulating the noise, e.g. 18x1 increments
    % factor * randn(10, 1).
    %   Implements eq:pf-noise-tether-inputs, eq:pf-noise-common-inputs,
    %   eq:pf-fixed-scale-diffusion, eq:pf-noise-psd
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        state (18, 1) double {mustBeReal, mustBeFinite}
        eta (1, 1) double {mustBeReal, mustBeFinite, ...
                           mustBeGreaterThan(eta, 0), mustBeLessThan(eta, 1)}
        process_noise (1, 1) struct
    end

    fields = ["tension_psd", "transverse_psd", "body_3_acceleration_psd", ...
              "common_acceleration_psd"];
    for field = fields
        validateattributes(process_noise.(field), {'double'}, ...
                           {'scalar', 'real', 'finite', 'nonnegative'}, ...
                           mfilename, char(field));
    end

    % Tether line of sight from body 1 to body 2.
    direction = state(coa.util.positionRows(2)) - state(coa.util.positionRows(1));
    if norm(direction) == 0
        error('coa:filter:processNoise:Coincident', ...
              'Tether endpoints must be distinct.');
    end

    direction = direction / norm(direction);
    transverse = eye(3) - direction * direction';

    % Noise enters the velocity rows. An internal tether force F gives body 1
    % F / m1 and body 2 -F / m2; with unit total mass, m1 = 1 - eta and m2 = eta.
    % Common noise is the same acceleration on both tether endpoints, and the
    % payload noise acts on body 3 alone.
    body_1 = coa.util.velocityRows(1);
    body_2 = coa.util.velocityRows(2);
    body_3 = coa.util.velocityRows(3);
    radial_shape = zeros(numel(state), 1);
    radial_shape(body_1) = direction / (1 - eta);
    radial_shape(body_2) = -direction / eta;
    transverse_shape = zeros(numel(state), 3);
    transverse_shape(body_1, :) = transverse / (1 - eta);
    transverse_shape(body_2, :) = -transverse / eta;
    payload_shape = zeros(numel(state), 3);
    payload_shape(body_3, :) = eye(3);
    common_shape = zeros(numel(state), 3);
    common_shape([body_1, body_2], :) = [eye(3); eye(3)];

    radial_covariance = process_noise.tension_psd * (radial_shape * radial_shape');
    transverse_covariance = process_noise.transverse_psd * ...
                            (transverse_shape * transverse_shape');
    payload_covariance = process_noise.body_3_acceleration_psd * ...
                         (payload_shape * payload_shape');
    common_covariance = process_noise.common_acceleration_psd * ...
                        (common_shape * common_shape');
    covariance = radial_covariance + transverse_covariance + ...
                 payload_covariance + common_covariance;

    if nargout > 1
        factor = [sqrt(process_noise.tension_psd) * radial_shape, ...
                  sqrt(process_noise.transverse_psd) * transverse_shape, ...
                  sqrt(process_noise.body_3_acceleration_psd) * payload_shape, ...
                  sqrt(process_noise.common_acceleration_psd) * common_shape];
    end
end
