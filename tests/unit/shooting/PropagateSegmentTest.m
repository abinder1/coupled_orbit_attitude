% Copyright (c) 2026 Andrew Binder

classdef PropagateSegmentTest < matlab.unittest.TestCase
    % Tests eq:hh-variational and eq:hh-segment-partials.
    properties
        progress_event = []
    end
    methods (TestMethodSetup)

        function addDependencyPaths(tc)
            % Put the code under test on the path for this class.
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            original_path = path;
            addpath(fullfile(root, 'toolbox'), fullfile(root, 'tests', 'support'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'toolbox'), ...
                    fullfile(root, 'external', 'ephem_integrator', 'tests', 'support'));
            tc.addTeardown(@path, original_path);
        end

    end

    methods (Test)

        function reportsSegmentProgress(tc)
            % progress_fn receives the segment start and duration.
            [parameters, ~] = circularEphemerisInputs();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            progress_fn = @(event) recordEvent(tc, event);
            coa.shooting.propagateSegment(0.3, 0.02, state, 0, parameters, ...
                                          'progress_fn', progress_fn);
            tc.verifyEqual(tc.progress_event.start_time, 0.3);
            tc.verifyEqual(tc.progress_event.duration, 0.02);
        end

        function partialsMatchIndependentStatePropagations(tc)
            % The STM and the epsilon, duration and start-epoch partials match central
            % differences of plain propagations.
            [parameters, ~, ~] = syntheticEphemerisInputs();
            start_time = 0.12;
            duration = 0.02;
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            epsilon = 0.5;
            actual = coa.shooting.propagateSegment(start_time, duration, state, ...
                                                   epsilon, parameters);
            step = 1e-5;
            numeric_stm = zeros(6);
            for k = 1:6
                delta = zeros(6, 1);
                delta(k) = step;
                plus = finalState(start_time, duration, state + delta, epsilon, ...
                                  parameters);
                minus = finalState(start_time, duration, state - delta, epsilon, ...
                                   parameters);
                numeric_stm(:, k) = (plus - minus) / (2 * step);
            end
            plus = finalState(start_time, duration, state, epsilon + step, parameters);
            minus = finalState(start_time, duration, state, epsilon - step, parameters);
            numeric_epsilon = (plus - minus) / (2 * step);
            plus = finalState(start_time, duration + step, state, epsilon, parameters);
            minus = finalState(start_time, duration - step, state, epsilon, parameters);
            numeric_duration = (plus - minus) / (2 * step);
            epoch_step = 2e-5;
            plus = finalState(start_time + epoch_step, duration, state, epsilon, ...
                              parameters);
            minus = finalState(start_time - epoch_step, duration, state, epsilon, ...
                               parameters);
            numeric_start = (plus - minus) / (2 * epoch_step);

            nominal = finalState(start_time, duration, state, epsilon, parameters);
            tc.verifyEqual(actual.final_state, nominal, 'AbsTol', 1e-11);
            tc.verifyLessThan(norm(actual.stm - numeric_stm, 'fro'), 1e-7);
            tc.verifyLessThan(norm(actual.d_depsilon - numeric_epsilon), 1e-7);
            tc.verifyLessThan(norm(actual.d_dduration - numeric_duration), 1e-7);
            tc.verifyLessThan(norm(actual.d_dstart - numeric_start), 1e-7);
            tc.verifyGreaterThan(norm(numeric_start), 1e-8);
        end

        function circularCr3bpIsAutonomous(tc)
            % On the circular fixture the dynamics are autonomous and model-independent,
            % so d_dstart and d_depsilon vanish.
            [parameters, ~] = circularEphemerisInputs();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            segment = coa.shooting.propagateSegment(0.3, 0.02, state, 0, parameters);
            tc.verifyLessThan(norm(segment.d_dstart), 1e-9);
            tc.verifyLessThan(norm(segment.d_depsilon), 1e-10);
        end

        function epochPartialAcrossFixedEphemerisJump(tc)
            % Compare the identity with shifted propagations across a fixed jump.
            [parameters, ~] = circularEphemerisInputs();
            moon = parameters.ephemeris.moon;
            parameters.ephemeris.moon = @(time) discontinuousMoon(moon, time);
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            start_time = 0.3;
            duration = 0.02;
            actual = coa.shooting.propagateSegment(start_time, duration, state, ...
                                                   1, parameters);
            step = 1e-5;
            plus = finalState(start_time + step, duration, state, 1, parameters);
            minus = finalState(start_time - step, duration, state, 1, parameters);
            numeric = (plus - minus) / (2 * step);
            tc.verifyLessThan(norm(actual.d_dstart - numeric), 1e-7);
        end

        function rejectsInvalidTimeSpanAndIncompletePropagation(tc)
            % An unrepresentable end time and an early ODE stop raise errors.
            [parameters, ~] = circularEphemerisInputs();
            state = [0.6; 0.1; 0.12; 0.02; 0.24; 0.01];
            propagate = @coa.shooting.propagateSegment;
            tc.verifyError(@() propagate(1e12, 1e-6, state, 0, parameters), ...
                           'coa:shooting:propagateSegment:InvalidTimeSpan');
            tc.verifyError(@() propagate(0.3, 0.02, state, 0, parameters, ...
                                         'ode', odeset('Events', @stopEarly)), ...
                           'coa:shooting:propagateSegment:IncompletePropagation');
        end

    end
end

function relative = discontinuousMoon(moon, time)
    % Moon ephemeris with a velocity jump at the fixed epoch 0.31.
    relative = moon(time);
    if time >= 0.31
        relative(:, 3) = relative(:, 3) + 1e-4 * relative(:, 1);
    end
end

function recordEvent(tc, event)
    % Keep the last progress event for inspection.
    tc.progress_event = event;
end

function final = finalState(start_time, duration, state, epsilon, parameters)
    % Final state of a plain ode113 propagation of the homotopy dynamics.
    rhs = @(time, x) coa.shooting.homotopyDynamics(time, x, epsilon, parameters);
    options = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);
    solution = ode113(rhs, [start_time, start_time + duration], state, options);
    final = solution.y(:, end);
end

function [value, isterminal, direction] = stopEarly(time, ~)
    % Terminal event at t = 0.31, before the segment end.
    value = time - 0.31;
    isterminal = 1;
    direction = 1;
end
