% Copyright (c) 2026 Andrew Binder

function inputs = pulsatingTether()
    % PULSATINGTETHER Pulsating-frame tether model inputs.
    %   inputs = testInputs.pulsatingTether() returns the nondimensional
    %   inputs the coa.tether and coa.filter.stateCovarianceRhs tests share, a struct
    %   with fields:
    %     state     - 18x1 pulsating state [r1; r2; r3; v1; v2; v3]
    %     eta       - mass fraction of body 2 in the tethered pair
    %     frame     - separation, separation_rate and separation_accel of
    %                 the Earth-Moon line
    %     reference - tether length, rate, acceleration, stiffness and
    %                 damping
    %     mu        - Earth-Moon mass ratio
    %     free      - free acceleration @(t, x) of one [r; v] body (CR3BP)
    %     noise     - process-noise spectral densities
    inputs.state = [0.45; 0.12; 0.16; 0.62; 0.20; 0.12; 0.8; -0.1; 0.06; ...
                    0.02; 0.24; 0.01; 0.05; 0.18; -0.04; -0.03; 0.11; 0.02];
    inputs.eta = 0.31;
    inputs.frame = struct('separation', 1.3, 'separation_rate', 0.08, ...
                          'separation_accel', -0.03);
    inputs.reference = struct('length', 0.31, 'rate', -0.025, ...
                              'acceleration', 0.017, ...
                              'stiffness', 2.4, 'damping', 1.3);
    inputs.mu = coa.orbit.earthMoonMassRatio();
    inputs.free = @(~, x) coa.orbit.cr3bp(x, inputs.mu);
    inputs.noise = struct('tension_psd', 1e-6, 'transverse_psd', 1e-8, ...
                          'body_3_acceleration_psd', 1e-8, ...
                          'common_acceleration_psd', 2e-7);
end
