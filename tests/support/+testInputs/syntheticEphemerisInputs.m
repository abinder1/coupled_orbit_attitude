% Copyright (c) 2026 Andrew Binder

function [parameters, config, state] = syntheticEphemerisInputs()
    % SYNTHETICEPHEMERISINPUTS Scaled synthetic ephemeris, config and state.
    % Requires ephem_integrator/tests/support on the path for the fixture.
    spring_damper = struct('initial_length', 0.08, 'stiffness', 3, 'damping', 4);
    config = coa.sim.ScenarioConfig('mass_2_fraction', 0.3, 'tether_length_rate', 0, ...
                                    'spring_damper', spring_damper);

    % Scale the dynamics by the configuration's default Earth-Moon scales.
    fixture = peerFixtureInputs();
    force = emframe.makeForceModel(fixture.constants, [10, 399, 301], true);
    scales = struct('length', config.length_scale, 'time', config.time_scale);
    parameters = emframe.prepareScaledDynamics(fixture.ephemeris, ...
                                               [0, 172800], force, scales);
    state = [0.6; 0.1; 0.12; 0.67; 0.04; 0.17; 0.8; 0.2; 0.1; ...
             0.02; 0.24; 0.01; 0.03; 0.2; 0.02; -0.02; 0.15; 0.1];
end
