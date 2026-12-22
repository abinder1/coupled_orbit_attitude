% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        CalibratedProcessNoiseTest < matlab.unittest.TestCase
    % Tests for coa.sim.internal.estimate.calibratedProcessNoise
    % (eq:pf-psd-scaling, eq:pf-tether-noise-floor). The PSDs come from
    % experiments/tether_filter/tetherNoiseCalibration (eq:pf-calibrated-psd, tested
    % in CalibrateProcessNoiseTest), whose results are the table after
    % eq:pf-tether-noise-floor in docs/derivations/pulsating_filter.tex.
    % The scaling test copies the code's four stored PSDs and checks only the
    % unit conversion; the derivation-table test is the independent check of
    % the stored values themselves.

    properties (Constant)
        fields = ["tension_psd", "transverse_psd", "body_3_acceleration_psd", ...
                  "common_acceleration_psd"]
    end

    methods (Test)

        function scalesPhysicalPsdsToSolverUnits(tc)
            % eq:pf-psd-scaling with L_* = 1000 km = 1e6 m and T_* = 100 s:
            % q_* = T_*^3 / L_*^2 * q_phys = 1e6 / 1e12 * q_phys = 1e-6 q_phys.
            config = coa.sim.ScenarioConfig('length_scale', 1000, 'time_scale', 100);
            noise = coa.sim.internal.estimate.calibratedProcessNoise(config);

            % Physical PSDs [m^2/s^3]: the tether floor, then the calibration.
            physical = [5.05351136458e-9, 4.23983572528e-12, 7.0479344e-7, ...
                        7.0816722e-7];
            for k = 1:numel(tc.fields)
                tc.verifyEqual(noise.(tc.fields(k)), 1e-6 * physical(k), ...
                               'RelTol', 1e-14, tc.fields(k));
            end
        end

        function physicalPsdsMatchTheDerivationTable(tc)
            % Map the default scenario's solver PSDs back to m^2/s^3,
            % q_phys = L_*^2 / T_*^3 * q_* with L_* in metres, and compare
            % with the table after eq:pf-tether-noise-floor (three figures).
            config = coa.sim.ScenarioConfig();
            noise = coa.sim.internal.estimate.calibratedProcessNoise(config);
            length_m = 1000 * config.length_scale;
            to_physical = length_m^2 / config.time_scale^3;

            table_psd = [5.05e-9, 4.24e-12, 7.05e-7, 7.08e-7];
            for k = 1:numel(tc.fields)
                % Three significant figures round to within 0.5% here.
                tc.verifyEqual(noise.(tc.fields(k)) * to_physical, table_psd(k), ...
                               'RelTol', 5e-3, tc.fields(k));
            end
        end

    end
end
