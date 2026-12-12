% Copyright (c) 2026 Andrew Binder

function [covariance, factor] = processNoise(state, eta, process_noise)
    % PROCESSNOISE Fixed-scale acceleration noise covariance.
    %   covariance = coa.filter.processNoise(state, eta, process_noise)
    % Returns the 18x18 G*Q*G' in positions-then-velocities ordering per
    % solver time, for the 18x1 state [r1; r2; r3; v1; v2; v3] and
    % eta = m2 / (m1 + m2). process_noise holds the scalar PSDs tension_psd
    % (along the tether), transverse_psd (across it) and
    % body_3_acceleration_psd. An optional common_acceleration_psd drives
    % both tether endpoints equally.
    % [covariance, factor] = coa.filter.processNoise(___) also returns an
    % 18-by-k factor with covariance = factor * factor' (k = 7, or 10 with
    % the common term), each column a noise shape times sqrt(PSD). The
    % columns vary smoothly with the tether direction, so they suit
    % simulating the noise, e.g. 18-by-1 increments factor * randn(k, 1).
    %   Implements eq:pf-noise-tether-inputs, eq:pf-noise-common-inputs,
    %   eq:pf-fixed-scale-diffusion, eq:pf-noise-psd
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        state (18, 1) double {mustBeReal, mustBeFinite}
        eta (1, 1) double {mustBeReal, mustBeFinite, ...
                           mustBeGreaterThan(eta, 0), mustBeLessThan(eta, 1)}
        process_noise (1, 1) struct
    end

    fields = ["tension_psd", "transverse_psd", "body_3_acceleration_psd"];
    for field = fields
        validateattributes(process_noise.(field), {'double'}, ...
                           {'scalar', 'real', 'finite', 'nonnegative'}, ...
                           mfilename, char(field));
    end

    % Tether line of sight from body 1 to body 2.
    direction = state(4:6) - state(1:3);
    if norm(direction) == 0
        error('coa:filter:processNoise:Coincident', ...
              'Tether endpoints must be distinct.');
    end

    direction = direction / norm(direction);
    transverse = eye(3) - direction * direction';

    % Noise enters the velocity rows. An internal tether force F gives body 1
    % F / m1 and body 2 -F / m2; with unit total mass, m1 = 1 - eta and m2 = eta.
    radial_shape = [zeros(9, 1); direction / (1 - eta); -direction / eta; zeros(3, 1)];
    transverse_shape = [zeros(9, 3); transverse / (1 - eta); ...
                        -transverse / eta; zeros(3, 3)];
    payload_shape = [zeros(15, 3); eye(3)];

    radial_covariance = process_noise.tension_psd * (radial_shape * radial_shape');
    transverse_covariance = process_noise.transverse_psd * ...
                            (transverse_shape * transverse_shape');
    payload_covariance = process_noise.body_3_acceleration_psd * ...
                         (payload_shape * payload_shape');
    covariance = radial_covariance + transverse_covariance + payload_covariance;

    if isfield(process_noise, 'common_acceleration_psd')
        validateattributes(process_noise.common_acceleration_psd, {'double'}, ...
                           {'scalar', 'real', 'finite', 'nonnegative'}, ...
                           mfilename, 'common_acceleration_psd');
        common_shape = [zeros(9, 3); eye(3); eye(3); zeros(3)];
        covariance = covariance + process_noise.common_acceleration_psd * ...
                     (common_shape * common_shape');
    end

    if nargout > 1
        factor = [sqrt(process_noise.tension_psd) * radial_shape, ...
                  sqrt(process_noise.transverse_psd) * transverse_shape, ...
                  sqrt(process_noise.body_3_acceleration_psd) * payload_shape];
        if isfield(process_noise, 'common_acceleration_psd')
            factor = [factor, sqrt(process_noise.common_acceleration_psd) * ...
                      common_shape];
        end
    end
end
