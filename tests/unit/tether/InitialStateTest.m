% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        InitialStateTest < matlab.unittest.TestCase
    % Tests for coa.tether.initialState (eq:pf-tether-initial-state)

    methods (Test)

        function matchesPinnedReference(tc)
            % Pinned at full precision; the values follow by hand from p1 = c + eta*L*e,
            % p2 = c - (1 - eta)*L*e and relative velocity (spin - 1) z x L*e + L_dot*e.
            com = [0.2; -0.1; 0.3; 0.04; 0.2; -0.03];
            state = coa.tether.initialState(com, 0.27, defaultTether());
            expected = [0.20018000000000002; -0.099640000000000006; ...
                        0.30036000000000002; 0.19951333333333335; ...
                        -0.10097333333333335; 0.29902666666666666; ...
                        0.039621999999999997; 0.19951400000000002; ...
                        -0.030539999999999998; 0.041022000000000003; ...
                        0.20131400000000002; -0.028539999999999999];
            tc.verifyEqual(state, expected, "AbsTol", 1e-15);
        end

        function preservesCenterOfMassAndRelativeMotion(tc)
            % For eta from 0 to 1 and shrinking, fixed and growing lengths: the mass-
            % weighted mean is the COM, p1 - p2 = L*e, and v1 - v2 is the spin relative
            % to the rotating frame, (spin - 1) z x L*e, plus the stretch rate L_dot*e.
            com = [0.2; -0.1; 0.3; 0.04; 0.2; -0.03];
            tether = defaultTether();
            separation = tether.length * tether.direction;

            for eta = [0, 0.27, 0.5, 1]
                for length_rate = [-0.003, 0, 0.005]
                    tether.length_rate = length_rate;
                    state = coa.tether.initialState(com, eta, tether);
                    p1 = state(1:3);
                    p2 = state(4:6);
                    v1 = state(7:9);
                    v2 = state(10:12);

                    tc.verifyEqual((1 - eta) * p1 + eta * p2, com(1:3), ...
                                   "AbsTol", 1e-15);
                    tc.verifyEqual((1 - eta) * v1 + eta * v2, com(4:6), ...
                                   "AbsTol", 1e-15);
                    tc.verifyEqual(p1 - p2, separation, "AbsTol", 1e-15);
                    expected_velocity = cross((tether.spin_rate - 1) * [0; 0; 1], ...
                                              separation) + ...
                                        length_rate * tether.direction;
                    tc.verifyEqual(v1 - v2, expected_velocity, "AbsTol", 1e-15);
                end
            end
        end

        function rejectsInvalidMassFraction(tc)
            % A mass fraction of 1.1 must fail its validator.
            tc.verifyError(@() coa.tether.initialState(zeros(6, 1), 1.1, ...
                                                       defaultTether()), ...
                           'MATLAB:validators:mustBeLessThanOrEqual');
        end

        function rejectsInvalidTether(tc)
            % Each bad field fails its own check. [2; 0; 0] would put the bodies twice
            % the length apart, since the direction is used as given.
            not_unit = 'coa:validate:mustBeUnitVector:NotUnit';
            % Field, bad value, error id.
            invalid = {'length', 0, 'MATLAB:validators:mustBePositive'
                       'length', int32(1), 'MATLAB:validators:mustBeA'
                       'length_rate', Inf, 'MATLAB:validators:mustBeFinite'
                       'spin_rate', NaN, 'MATLAB:validators:mustBeFinite'
                       'direction', [2; 0; 0], not_unit
                       'direction', [1; 0; NaN], not_unit
                       'direction', [1, 0, 0], 'MATLAB:initialState:incorrectSize'};
            start = @(tether) coa.tether.initialState(zeros(6, 1), 0.5, tether);
            for k = 1:size(invalid, 1)
                tether = defaultTether();
                tether.(invalid{k, 1}) = invalid{k, 2};
                tc.verifyError(@() start(tether), invalid{k, 3});
            end
            tether = rmfield(defaultTether(), 'spin_rate');
            tc.verifyError(@() start(tether), ...
                           'MATLAB:nonExistentField');
        end

    end
end

function tether = defaultTether()
    % A reeling-in tether along a tilted unit direction (nondimensional).
    tether = struct('length', 0.002, 'length_rate', -0.003, ...
                    'spin_rate', 1.3, 'direction', [1; 2; 2] / 3);
end
