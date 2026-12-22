% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        CalibrateProcessNoiseTest < matlab.unittest.TestCase
    % Tests for tetherFilterSupport.calibrateProcessNoise
    % (eq:pf-mismatch-combinations, eq:pf-mismatch-rms-tether,
    % eq:pf-mismatch-rms-body, eq:pf-calibrated-psd)
    methods (Test)

        function recoversAKnownMismatch(tc)
            % A model that misses alpha * r + beta * (z x r), with r the rotating
            % position, has a mismatch worked out by hand: alpha stretches the tether
            % and beta turns it.
            [config, parameters, scenario] = flatTetherScenario();
            alpha = 3e-10;  % [1/s^2]
            beta = 2e-10;   % [1/s^2]
            gain = alpha * eye(3) + beta * coa.util.skew([0; 0; 1]);
            missing = @(state) config.time_scale^2 * gain * state(1:3);
            model = @(time, state) ...
                coa.orbit.ephemerisPulsatingAcceleration(time, state, parameters) - ...
                missing(state);
            psd = tetherFilterSupport.calibrateProcessNoise(config, parameters, ...
                                                            scenario, model);

            % Across the tether of constant length D [m], the mismatch is alpha * D
            % along it and beta * D over two axes across it.
            eta = config.mass_2_fraction;
            gamma = 1 / (1 - eta) + 1 / eta;
            averaging_s = 3300;
            length_m = 1000 * config.tether_length_km;

            % The frame tilts by about 4e-4 rad in this arc while the spin plane
            % stays put. beta does not act on the out-of-plane part of the tether,
            % so its square is short by at most (4e-4)^2 = 2e-7.
            tolerance = 1e-6;
            tc.verifyEqual(psd.tension_psd, ...
                           averaging_s * (alpha * length_m / gamma)^2, ...
                           'RelTol', tolerance);
            tc.verifyEqual(psd.transverse_psd, ...
                           averaging_s * (beta * length_m / gamma)^2 / 2, ...
                           'RelTol', tolerance);

            % The payload and the center of mass hardly move in this arc, so their
            % mean squares are close to those halfway.
            middle = coa.sim.reportingStates(config.duration / 2, ...
                                             deval(scenario.truth_solution, ...
                                                   config.duration / 2), parameters);
            to_meters = 1000 * config.length_scale;
            payload = to_meters * middle(7:9);
            center = to_meters * ((1 - eta) * middle(1:3) + eta * middle(4:6));
            motion = 1e-3;
            tc.verifyEqual(psd.body_3_acceleration_psd, ...
                           averaging_s * norm(gain * payload)^2 / 3, 'RelTol', motion);
            tc.verifyEqual(psd.common_acceleration_psd, ...
                           averaging_s * norm(gain * center)^2 / 3, 'RelTol', motion);
        end

        function isZeroForThePerfectModel(tc)
            % The ephemeris itself has no mismatch.
            [config, parameters, scenario] = flatTetherScenario();
            model = @(time, state) ...
                coa.orbit.ephemerisPulsatingAcceleration(time, state, parameters);
            psd = tetherFilterSupport.calibrateProcessNoise(config, parameters, ...
                                                            scenario, model);
            tc.verifyEqual(cell2mat(struct2cell(psd)), zeros(4, 1));
        end

    end
end

function [config, parameters, scenario] = flatTetherScenario()
    % The short synthetic scenario with the tether spinning in the x-y plane.
    [parameters, config] = testInputs.syntheticScenarioInputs();
    config.tether_direction = [1; 0; 0];
    state = coa.sim.makeInitialEstimate(config, parameters);
    scenario = coa.sim.propagateScenario(state, config, parameters);
end
