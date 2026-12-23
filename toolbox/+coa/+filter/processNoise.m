% Copyright (c) 2026 Andrew Binder

function covariance = processNoise(state, eta, process_noise)
    % PROCESSNOISE Fixed-scale acceleration noise covariance.
    %   covariance = coa.filter.processNoise(state, eta, process_noise)
    % Returns the 18x18 G*Q*G' in positions-then-velocities ordering per
    % solver time, for the 18x1 state [r1; r2; r3; v1; v2; v3] and
    % eta = m2 / (m1 + m2). process_noise holds the required scalar PSDs
    % tension_psd (along the tether), transverse_psd (across it),
    % body_3_acceleration_psd and common_acceleration_psd (drives both tether
    % endpoints equally); set a PSD to 0 to turn its source off.
    %   Implements eq:pf-noise-tether-inputs, eq:pf-noise-common-inputs,
    %   eq:pf-fixed-scale-diffusion, eq:pf-noise-psd
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        state (18, 1) double {mustBeReal, mustBeFinite}
        eta (1, 1) double {mustBeReal, mustBeFinite, ...
                           mustBeGreaterThan(eta, 0), mustBeLessThan(eta, 1)}
        process_noise (1, 1) struct {coa.validate.mustBeNoisePsds}
    end

    % Tether line of sight from body 1 to body 2.
    direction = state(coa.util.positionRows(2)) - state(coa.util.positionRows(1));
    if norm(direction) == 0
        error('coa:filter:processNoise:Coincident', ...
              'Tether endpoints must be distinct.');
    end

    direction = direction / norm(direction);
    covariance = coa.filter.internal.noiseCovariance(direction, eta, process_noise);
end
