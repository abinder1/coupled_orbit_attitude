% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        PropagateSegmentTest < matlab.unittest.TestCase
    % Tests for coa.shooting.propagateSegment (eq:hh-variational,
    % eq:hh-segment-partials).
    properties
        progress_events = {}
    end
    methods (Test)

        function reportsSegmentProgress(tc)
            % progress_fn receives the segment start and duration.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            state = testInputs.cislunarState();
            progress_fn = @(event) recordProgressEvent(tc, event);
            coa.shooting.propagateSegment(0.3, 0.02, state, 0, parameters, ...
                                          'progress_fn', progress_fn);
            tc.verifyEqual(tc.progress_events{end}.start_time, 0.3);
            tc.verifyEqual(tc.progress_events{end}.duration, 0.02);
        end

        function partialsMatchIndependentStatePropagations(tc)
            % The STM and the epsilon, duration and start-epoch partials match central
            % differences of plain propagations.
            [parameters, ~, ~] = testInputs.syntheticEphemerisInputs();
            start_time = 0.12;
            duration = 0.02;
            state = testInputs.cislunarState();
            epsilon = 0.5;
            actual = coa.shooting.propagateSegment(start_time, duration, state, ...
                                                   epsilon, parameters);
            step = 1e-5;
            epoch_step = 2e-5;
            of_state = @(x) finalState(start_time, duration, x, epsilon, parameters);
            of_epsilon = @(e) finalState(start_time, duration, state, e, parameters);
            of_duration = @(d) finalState(start_time, d, state, epsilon, parameters);
            of_start = @(t) finalState(t, duration, state, epsilon, parameters);
            noise = referenceOdeTolerance();
            verify = @(partial, f, x, h) ...
                verifyCentralDifferenceJacobian(tc, partial, f, x, ...
                                                "step", h, "noise", noise);

            nominal = finalState(start_time, duration, state, epsilon, parameters);
            tc.verifyEqual(actual.final_state, nominal, 'AbsTol', 1e-11);
            verify(actual.stm, of_state, state, step);
            verify(actual.d_depsilon, of_epsilon, epsilon, step);
            verify(actual.d_dduration, of_duration, duration, step);
            verify(actual.d_dstart, of_start, start_time, epoch_step);
            numeric_start = centralDifferenceJacobian(of_start, start_time, ...
                                                      "step", epoch_step);
            tc.verifyGreaterThan(norm(numeric_start), 1e-8);
        end

        function circularCr3bpIsAutonomous(tc)
            % On the circular fixture the dynamics are autonomous and model-independent,
            % so d_dstart and d_depsilon vanish.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            state = testInputs.cislunarState();
            segment = coa.shooting.propagateSegment(0.3, 0.02, state, 0, parameters);
            tc.verifyLessThan(norm(segment.d_dstart), 1e-9);
            tc.verifyLessThan(norm(segment.d_depsilon), 1e-10);
        end

        function epochPartialAcrossFixedEphemerisJump(tc)
            % Compare the identity with shifted propagations across a fixed jump.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            moon = parameters.ephemeris.moon;
            parameters.ephemeris.moon = @(time) discontinuousMoon(moon, time);
            state = testInputs.cislunarState();
            start_time = 0.3;
            duration = 0.02;
            actual = coa.shooting.propagateSegment(start_time, duration, state, ...
                                                   1, parameters);
            of_start = @(t) finalState(t, duration, state, 1, parameters);
            verifyCentralDifferenceJacobian(tc, actual.d_dstart, of_start, ...
                                            start_time, "step", 1e-5, ...
                                            "noise", referenceOdeTolerance());
        end

        function rejectsInvalidTimeSpanAndIncompletePropagation(tc)
            % A duration that is not positive, an unrepresentable end time and
            % an early ODE stop raise errors.
            [parameters, ~] = testInputs.circularEphemerisInputs();
            state = testInputs.cislunarState();
            propagate = @coa.shooting.propagateSegment;
            for span = {[0.3, 0], [0.3, -0.02], [1e12, 1e-6]}
                tc.verifyError(@() propagate(span{1}(1), span{1}(2), state, 0, ...
                                             parameters), ...
                               'coa:shooting:propagateSegment:InvalidTimeSpan');
            end
            tc.verifyError(@() propagate(0.3, 0.02, state, 0, parameters, ...
                                         'ode', odeset('Events', @stopEarly)), ...
                           'coa:util:integrateToEnd:IncompletePropagation');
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

function final = finalState(start_time, duration, state, epsilon, parameters)
    % Final state of a plain ode113 propagation of the homotopy dynamics.
    rhs = @(time, x) coa.shooting.homotopyRhs(time, x, epsilon, parameters);
    tolerance = referenceOdeTolerance();
    options = odeset('RelTol', tolerance, 'AbsTol', tolerance);
    solution = ode113(rhs, [start_time, start_time + duration], state, options);
    final = solution.y(:, end);
end

function [value, isterminal, direction] = stopEarly(time, ~)
    % Terminal event at t = 0.31, before the segment end.
    value = time - 0.31;
    isterminal = 1;
    direction = 1;
end
