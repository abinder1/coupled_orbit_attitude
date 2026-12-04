% Copyright (c) 2026 Andrew Binder

classdef PulsatingScenario
    % Ephemeris truth and CR3BP filter propagation in pulsating coordinates.
    methods (Static)

        function state = makeInitialState(config)
            % Initialize in rotating coordinates before converting the tether.
            import tetherFilterDemoSupport.*
            PulsatingScenario.validateConfig(config);
            rotating = Scenario.initialTetherState(config);
            parameters = config.ephemeris_parameters;
            tether = PulsatingScenario.pulsatingTetherState(rotating, parameters);
            tether_rhs = PulsatingScenario.truthDynamicsFunction(config);
            payload_rhs = PulsatingScenario.singleBodyFunction(config);
            state = Scenario.rendezvousState(tether, config.duration, tether_rhs, ...
                                             payload_rhs);
        end

        function tether = pulsatingTetherState(rotating, parameters)
            % Convert the fixed-scale tether [p1; p2; v1; v2] at epoch zero.
            import tetherFilterDemoSupport.*
            frame = PulsatingScenario.frameScales(0, parameters);
            convert = @coa.frame.rotatingToPulsatingState;
            x1 = convert([rotating(1:3); rotating(7:9)], frame.separation, ...
                         frame.separation_rate, frame.rate);
            x2 = convert([rotating(4:6); rotating(10:12)], frame.separation, ...
                         frame.separation_rate, frame.rate);
            tether = [x1(1:3); x2(1:3); x1(4:6); x2(4:6)];
        end

        function scenario = propagateScenario(initial_state, config)
            % Propagate pulsating truth without changing the existing demo.
            import tetherFilterDemoSupport.*
            rhs = PulsatingScenario.truthDynamicsFunction(config);
            scenario.truth_solution = Scenario.propagateTruth(initial_state, ...
                                                              config.duration, rhs);
        end

        function [state, covariance, factor] = makeInitialEstimate(config)
            % Initialize pulsating truth and transform the existing uncertainty.
            import tetherFilterDemoSupport.*
            state = PulsatingScenario.makeInitialState(config);
            [rotating_covariance, rotating_factor] = Scenario.initialCovariance(config);
            frame = PulsatingScenario.frameScales(0, config.ephemeris_parameters);
            jacobian = @coa.frame.pulsatingThreeBodyJacobian;
            J = jacobian(frame.separation, frame.separation_rate, frame.rate);
            factor = J \ rotating_factor;
            covariance = (J \ rotating_covariance) / J';
        end

        function rhs = filterDynamicsFunction(config, process_noise)
            % CR3BP filter in pulsating coordinates and fixed-scaled solver time.
            import tetherFilterDemoSupport.*
            PulsatingScenario.validateConfig(config);
            rhs = @(time, packed) ...
                PulsatingScenario.filterDerivative(time, packed, config, process_noise);
        end

        function noise = calibratedProcessNoise(config)
            % Effective white-noise PSDs calibrated to the default four-hour case.
            % Physical units are m^2/s^3; convert to fixed-scaled solver units.
            scale = config.time_scale^3 / (1000 * config.length_scale)^2;
            noise = struct('tension_psd', 5.05351136458e-7 * scale, ...
                           'transverse_psd', 4.23983572528e-10 * scale, ...
                           'body_3_acceleration_psd', 2.9859779473e-6 * scale, ...
                           'common_acceleration_psd', 1.21667263907e-6 * scale);
        end

        function rhs = truthDynamicsFunction(config)
            % Build the state-only ephemeris tether RHS in fixed-scaled time.
            import tetherFilterDemoSupport.*
            PulsatingScenario.validateConfig(config);
            rhs = @(time, state) PulsatingScenario.truthDerivative(time, state, config);
        end

        function rhs = singleBodyFunction(config)
            % Free-body RHS for the payload's backward rendezvous leg.
            import tetherFilterDemoSupport.*
            PulsatingScenario.validateConfig(config);
            parameters = config.ephemeris_parameters;
            rhs = @(time, state) ...
                PulsatingScenario.singleBodyDerivative(time, state, parameters);
        end

        function derivative = truthDerivative(time, state, config)
            import tetherFilterDemoSupport.*
            parameters = config.ephemeris_parameters;
            frame = PulsatingScenario.frameScales(time, parameters);
            reference = PulsatingScenario.reference(time, config);
            free = @(t, x) coa.orbit.ephemerisPulsatingAcceleration(t, x, parameters);
            propagate = @coa.orbit.pulsatingTetheredThreeBodyRhs;
            derivative = propagate(time, state, config.mass_2_fraction, frame, ...
                                   reference, free);
        end

        function derivative = filterDerivative(time, packed, config, process_noise)
            import tetherFilterDemoSupport.*
            parameters = config.ephemeris_parameters;
            frame = PulsatingScenario.frameScales(time, parameters);
            force = parameters.force;
            mu = force.moonGm / (force.earthGm + force.moonGm);
            free = @(~, x) coa.orbit.cr3bp(x, mu);
            propagate = @coa.orbit.pulsatingTetheredThreeBodyEkfPropagation;
            derivative = propagate(time, packed, config.mass_2_fraction, frame, ...
                                   PulsatingScenario.reference(time, config), ...
                                   free, process_noise);
        end

        function reference = reference(time, config)
            spring = config.spring_damper;
            reference = struct('length', spring.initial_length + ...
                               time * config.tether_length_rate, ...
                               'rate', config.tether_length_rate, ...
                               'acceleration', 0, 'stiffness', spring.stiffness, ...
                               'damping', spring.damping);
        end

        function derivative = singleBodyDerivative(time, state, parameters)
            import tetherFilterDemoSupport.*
            frame = PulsatingScenario.frameScales(time, parameters);
            acceleration = coa.orbit.ephemerisPulsatingAcceleration(time, state, ...
                                                                    parameters);
            derivative = frame.rate * [state(4:6); acceleration];
        end

        function frame = frameScales(time, parameters)
            relative = parameters.ephemeris.moon(time);
            force = parameters.force;
            [length, length_rate, length_accel, rate, rate_dot] = ...
                coa.frame.pulsatingFrameScales(relative(:, 1:3), ...
                                               force.earthGm + force.moonGm);
            frame = struct('separation', length, 'separation_rate', length_rate, ...
                           'separation_accel', length_accel, ...
                           'rate', rate, 'rate_dot', rate_dot);
        end

        function validateConfig(config)
            if config.truth_model ~= "ephemeris"
                error('tetherFilterDemoSupport:PulsatingScenario:TruthModel', ...
                      'Pulsating truth requires an ephemeris truth configuration.');
            end
            if isempty(fieldnames(config.spring_damper))
                id = 'tetherFilterDemoSupport:PulsatingScenario:SpringDamperRequired';
                error(id, 'Pulsating truth requires the spring-damper tether model.');
            end
        end

    end
end
