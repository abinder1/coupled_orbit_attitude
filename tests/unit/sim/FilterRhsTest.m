% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        FilterRhsTest < matlab.unittest.TestCase
    % Tests for coa.sim.internal.estimate.filterRhs (eq:pf-spin-conservation)
    methods (Test)

        function modeledTetherKeepsItsInertialSpin(tc)
            % Nothing but the weak gravity gradient torques a tether of constant length,
            % so its modeled inertial spin must hold while the Earth-Moon distance
            % changes and the frame tilts (eq:pf-spin-conservation).
            [parameters, config] = testInputs.syntheticScenarioInputs();
            config.duration_s = 4 * coa.util.secondsPerHour();
            [times, spin] = modeledInertialSpin(config, parameters);
            spin_rate = vecnorm(spin);
            axis_angle = acos(min(1, spin(:, 1)' * spin ./ (spin_rate(1) * spin_rate)));

            % In units of the Kepler rate the gravity gradient is a few times 1 and
            % the squared spin 2e5, so it moves the spin rate by about 1e-5 of
            % itself and, over this arc of 0.04, the axis by less than 1e-3 rad.
            rate_tolerance = 5e-5;
            tc.verifyEqual(spin_rate, spin_rate(1) * ones(size(times)), ...
                           'RelTol', rate_tolerance);
            tc.verifyLessThan(max(axis_angle), 1e-3);

            % The Kepler-clock model lets the spin follow the square root of the
            % separation; the separation must change enough to show that.
            first = coa.frame.scales(times(1), parameters);
            last = coa.frame.scales(times(end), parameters);
            tc.verifyGreaterThan(abs(sqrt(last.separation / first.separation) - 1), ...
                                 5 * rate_tolerance);
        end

    end
end

function [times, spin] = modeledInertialSpin(config, parameters)
    % Propagate the filter's state, without covariance or noise, and return the
    % tether's inertial spin vector [3 x n] (d x d_dot) / |d|^2 at the times.
    no_noise = struct('tension_psd', 0, 'transverse_psd', 0, ...
                      'body_3_acceleration_psd', 0, 'common_acceleration_psd', 0);
    rhs = @(time, packed) ...
        coa.sim.internal.estimate.filterRhs(time, packed, config, parameters, no_noise);
    state = coa.sim.makeInitialEstimate(config, parameters);
    solution = coa.util.integrateToEnd(rhs, [0, config.duration], ...
                                       [state; zeros(18^2, 1)], ...
                                       odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
    to_inertial = @emframe.orbit.pulsatingToEmbInertial;
    times = linspace(0, config.duration, 25);
    spin = zeros(3, numel(times));
    for k = 1:numel(times)
        packed = deval(solution, times(k));
        moon = parameters.ephemeris.moon(times(k));
        body_1 = to_inertial(packed(coa.util.bodyRows(1)), moon);
        body_2 = to_inertial(packed(coa.util.bodyRows(2)), moon);
        relative = body_2 - body_1;
        spin(:, k) = cross(relative(1:3), relative(4:6)) / norm(relative(1:3))^2;
    end
end
