% Copyright (c) 2026 Andrew Binder

function inputs = tetheredEkfInputs()
    % TETHEREDEKFINPUTS Fixtures for the tetheredThreeBodyEkfPropagation tests.
    %   inputs = testInputs.tetheredEkfInputs() returns a struct with fields
    %     state      - 18x1 state, the first of testInputs.tetheredStates
    %     covariance - 18x18 covariance
    %     accel_fn   - CR3BP acceleration handle @(t, x) for one [r; v] body
    %     noise      - process noise with nonzero spectral densities
    %     no_noise   - process noise with every spectral density zero
    %     spring     - nondimensional spring-damper
    %     model      - tetheredThreeBodyEkfPropagation model with accel_fn,
    %                  spring, a default mass split and length rate, and no
    %                  process_noise; tests change the fields they sweep
    states = testInputs.tetheredStates();
    inputs.state = states{1};
    inputs.covariance = 1e-4 * eye(18);
    mu = coa.orbit.earthMoonMassRatio();
    inputs.accel_fn = @(~, state) coa.orbit.cr3bp(state, mu);
    inputs.noise = struct("tension_psd", 1e-6, "transverse_psd", 2e-7, ...
                          "body_3_acceleration_psd", 3e-7, ...
                          "common_acceleration_psd", 0);
    inputs.no_noise = struct("tension_psd", 0, "transverse_psd", 0, ...
                             "body_3_acceleration_psd", 0, ...
                             "common_acceleration_psd", 0);
    inputs.spring = struct("initial_length", 0.1, "stiffness", 3, "damping", 4);
    inputs.model = struct("mass_2_fraction", 0.3, "tether_length_rate", 0.1, ...
                          "accel_fn", inputs.accel_fn, "spring_damper", inputs.spring);
end
