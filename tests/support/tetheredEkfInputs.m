% Copyright (c) 2026 Andrew Binder

function [x, covariance, fn, noise, no_noise, spring] = tetheredEkfInputs()
    % TETHEREDEKFINPUTS Fixtures for the tetheredThreeBodyEkfPropagation tests.
    %   [x, covariance, fn, noise, no_noise, spring] = tetheredEkfInputs()
    %   returns an 18x1 state, an 18x18 covariance, a CR3BP acceleration
    %   handle, process noise with and without spectral density, and the
    %   nondimensional spring-damper that tetheredEkf uses.
    x = [0.3; 0.2; 0.1; 0.35; 0.1; 0.15; -0.5; 0.4; 0.2; ...
         0.01; -0.03; 0.04; -0.02; 0.05; 0.0; 0.1; 0.0; -0.1];
    covariance = 1e-4 * eye(18);
    fn = @(~, state) coa.orbit.cr3bp(state, 0.0121505856);
    noise = struct("tension_psd", 1e-6, "transverse_psd", 2e-7, ...
                   "body_3_acceleration_psd", 3e-7);
    no_noise = struct("tension_psd", 0, "transverse_psd", 0, ...
                      "body_3_acceleration_psd", 0);
    spring = struct("initial_length", 0.1, "stiffness", 3, "damping", 4);
end
