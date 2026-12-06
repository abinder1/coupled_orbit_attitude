% Copyright (c) 2026 Andrew Binder

function covariance = processNoise(state, eta, process_noise)
    % PROCESSNOISE Fixed-scale acceleration noise covariance.
    % Returns G*Q*G' in positions-then-velocities ordering per solver time.
    % An optional common_acceleration_psd drives both tether endpoints equally.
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
    direction = state(4:6) - state(1:3);
    if norm(direction) == 0
        error('coa:filter:processNoise:Coincident', ...
              'Tether endpoints must be distinct.');
    end
    direction = direction / norm(direction);
    transverse = eye(3) - direction * direction';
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
end
