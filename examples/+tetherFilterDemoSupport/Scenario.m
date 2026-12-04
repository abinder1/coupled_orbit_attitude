% Copyright (c) 2026 Andrew Binder

classdef Scenario
    % Shared initial conditions and propagation helpers for the tether scenario.
    methods (Static)

        function [covariance, factor] = initialCovariance(config)
            % Construct the fixed-scale rotating covariance and sampling factor.
            sigma = config.initial_sigma;
            for field = ["com_position", "relative_position", "payload_position"]
                sigma.(field) = sigma.(field) / config.length_scale;
            end
            for field = ["com_velocity", "relative_velocity", "payload_velocity"]
                sigma.(field) = sigma.(field) / 1000 * ...
                                config.time_scale / config.length_scale;
            end
            [covariance, factor] = ...
                coa.filter.tetherInitialCovariance(config.mass_2_fraction, sigma);
        end

        function tether_state = initialTetherState(config)
            % Initialize the tether in fixed-scale rotating coordinates.
            tether_length = config.tether_length_km / config.length_scale;
            spin_rate = config.spin_rate * config.time_scale;
            tether_rate = config.tether_length_rate;
            tether_state = coa.orbit.tetherInitialState(config.halo_state, ...
                                                        tether_length, ...
                                                        config.mass_2_fraction, ...
                                                        spin_rate, ...
                                                        tether_rate, ...
                                                        config.tether_direction);
            moon = config.ephemeris_parameters.ephemeris.moon(0);
            [~, frame_rate] = emframe.orbit.earthMoonFrameKinematics(moon);
            separation = tether_state(4:6) - tether_state(1:3);
            correction = cross([0; 0; 1] - frame_rate, separation);
            eta = config.mass_2_fraction;
            tether_state(7:9) = tether_state(7:9) - eta * correction;
            tether_state(10:12) = tether_state(10:12) + (1 - eta) * correction;
        end

        function state = rendezvousState(tether_state, duration, ...
                                         tether_rhs, payload_rhs)
            % Use absolute solver times for both legs of rendezvous.
            import tetherFilterDemoSupport.*

            % Body 3 is a placeholder here; it does not affect the tether dynamics.
            placeholder_state = [tether_state(1:6); tether_state(4:6); ...
                                 tether_state(7:12); tether_state(10:12)];
            tether_solution = ode113(tether_rhs, [0, duration], placeholder_state, ...
                                     odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
            if tether_solution.x(end) ~= duration
                error('tetherFilterDemoSupport:Scenario:TetherIncomplete', ...
                      'Tether propagation did not reach the rendezvous time.');
            end
            final_tether_state = tether_solution.y(:, end);

            catch_state = [final_tether_state(4:6); final_tether_state(13:15)];
            payload_state = Scenario.propagateSingleBody(catch_state, [duration, 0], ...
                                                         payload_rhs);

            % Reorder [p1; p2; v1; v2; p3; v3] as [p1; p2; p3; v1; v2; v3].
            combined_state = [tether_state; payload_state];
            state = [combined_state(1:6); combined_state(13:15); ...
                     combined_state(7:12); combined_state(16:18)];
        end

        function solution = propagateTruth(initial_state, duration, rhs)
            % Propagate through the entire requested scenario window.
            solution = ode113(rhs, [0, duration], initial_state, ...
                              odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
            if solution.x(end) ~= duration
                error('tetherFilterDemoSupport:Scenario:IncompleteTruthPropagation', ...
                      'Truth propagation did not reach the scenario end time.');
            end
        end

        function state = perturbInitialState(initial_state, initial_factor)
            % Draw a zero-mean initial error with the covariance used by the filter.
            state = initial_state + initial_factor * randn(18, 1);
        end

        function state = propagateSingleBody(state_0, time_span, rhs)
            % Coast [p; v] between the specified absolute scenario times.
            solution = ode113(rhs, time_span, state_0, ...
                              odeset('AbsTol', 1e-10, 'RelTol', 1e-10));
            if solution.x(end) ~= time_span(end)
                error('tetherFilterDemoSupport:Scenario:PayloadIncomplete', ...
                      'Payload propagation did not reach the requested time.');
            end
            state = solution.y(:, end);
        end

    end
end
