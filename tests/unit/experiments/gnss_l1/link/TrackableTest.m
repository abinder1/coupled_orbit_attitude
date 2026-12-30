% Copyright (c) 2026 Andrew Binder

classdef (SharedTestFixtures = {TestPathFixture}) ...
        TrackableTest < matlab.unittest.TestCase
    % Tests for the visibility functions of gnssL1Support (experiments/gnss_l1):
    % signalGeometry (Earth blocking, off-boresight angle), carrierToNoise
    % (the link budget) and trackable (beam edge, body cut, threshold). They
    % use made-up positions and patterns, so they need neither Mice nor the
    % pattern files.

    properties (Constant)
        receiver_km = [326000; 0; 0]   % on +x, about the L1 distance
        mask_radius_km = 6378.137 + 1000
        mask_margin_km = 1
        % The test geometries are exact integers, collinear at 0 and 180 deg,
        % and well conditioned elsewhere: acosd errs by a few eps of 180 deg
        % (about 1e-13 deg), so 1e-12 deg is rounding with margin.
        angle_tolerance_deg = 1e-12
        range_rel_tolerance = 4 * eps  % one vecnorm of exact integers

        % Link budget for an EIRP of 20 dBW at 350,000 km, worked by hand in
        % Python (double) with the exact constants: 20 - 20 log10(4 pi d f /
        % c) + 14 - 10 log10(k 182 K). The textbook form, path loss 92.4478 +
        % 20 log10(d [km]) + 20 log10(f [GHz]) = 207.27709 dB and k T_sys =
        % -228.59916 + 10 log10(182) = -205.99845 dBW/Hz, agrees to 3e-5 dB.
        hand_range_km = 350000
        hand_eirp_dbw = 20
        hand_cn0_dbhz = 32.721382093505554
        % Terms near 207 dB carry rounding of about eps * 207 = 5e-14 dB.
        cn0_tolerance_db = 1e-12

        threshold_dbhz = 23
        threshold_margin_db = 0.01
    end

    methods (Test)

        function satelliteBehindEarthIsBlocked(tc)
            % The line from directly behind Earth passes through its center.
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, ...
                                                         [-29600; 0; 0]);
            tc.verifyTrue(geometry.earth_blocked);
            tc.verifyEqual(geometry.off_boresight_deg, 0, ...
                           'AbsTol', tc.angle_tolerance_deg);
        end

        function maskEdgeSplitsGrazingLines(tc)
            % A line parallel to x at height y passes Earth's center at y.
            heights_km = tc.mask_radius_km + [-1, 1] * tc.mask_margin_km;
            for k = 1:2
                y = heights_km(k);
                receiver = tc.receiver_km + [0; y; 0];
                geometry = gnssL1Support.link.signalGeometry(receiver, [-20000; y; 0]);
                tc.verifyEqual(geometry.earth_blocked, k == 1, ...
                               sprintf('height %.3f km', y));
            end
        end

        function satelliteOnReceiverSideIsNotBlocked(tc)
            % The infinite line runs through Earth, the segment does not.
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, [20000; 0; 0]);
            tc.verifyFalse(geometry.earth_blocked);
            tc.verifyEqual(geometry.off_boresight_deg, 180, ...
                           'AbsTol', tc.angle_tolerance_deg);
        end

        function offBoresightMatchesRightTriangle(tc)
            % Satellite on +y: boresight -y, receiver along (326000, -29600).
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, [0; 29600; 0]);
            along_km = tc.receiver_km(1);
            tc.verifyEqual(geometry.off_boresight_deg, atand(along_km / 29600), ...
                           'AbsTol', tc.angle_tolerance_deg);
            tc.verifyEqual(geometry.range_km, hypot(along_km, 29600), ...
                           'RelTol', tc.range_rel_tolerance);
        end

        function geometryIsSampleBySatellite(tc)
            % Two samples, three satellites: T-by-N output, each entry its
            % own pair. The receiver crosses to -x in sample 2, so satellite
            % 1 (on -x) is blocked only in sample 1 and satellite 2 (on +x)
            % only in sample 2; satellite 3, on +y, is never blocked.
            receiver = [tc.receiver_km, -tc.receiver_km];
            satellites = cat(3, repmat([-29600; 0; 0], 1, 2), ...
                             repmat([20000; 0; 0], 1, 2), ...
                             repmat([0; 29600; 0], 1, 2));
            geometry = gnssL1Support.link.signalGeometry(receiver, satellites);
            tc.verifyEqual(geometry.earth_blocked, [true, false, false
                                                    false, true, false]);
            tc.verifyEqual(geometry.range_km(1, 2), tc.receiver_km(1) - 20000, ...
                           'RelTol', tc.range_rel_tolerance);
            tc.verifyEqual(geometry.range_km(2, 2), tc.receiver_km(1) + 20000, ...
                           'RelTol', tc.range_rel_tolerance);
        end

        function sampleCountMismatchIsAnError(tc)
            % The receiver and the satellites must share their samples.
            receiver = [tc.receiver_km, tc.receiver_km];
            satellites = repmat([-29600; 0; 0], 1, 3);
            call = @() gnssL1Support.link.signalGeometry(receiver, satellites);
            tc.verifyError(call, 'gnssL1:link:signalGeometry:SampleCount');
        end

        function linkBudgetMatchesHandValue(tc)
            cn0 = gnssL1Support.link.carrierToNoise(tc.hand_range_km, tc.hand_eirp_dbw);
            tc.verifyEqual(cn0, tc.hand_cn0_dbhz, 'AbsTol', tc.cn0_tolerance_db);
        end

        function thresholdSplitsAt23(tc)
            % EIRPs that put C/N0 just above and just below 23 dB-Hz.
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, ...
                                                         [-20000; 10000; 0]);
            edge_dbw = tc.threshold_dbhz - ...
                gnssL1Support.link.carrierToNoise(geometry.range_km, 0);
            for margin = [1, -1] * tc.threshold_margin_db
                patterns.flat = TrackableTest.flatPattern(edge_dbw + margin);
                visibility = gnssL1Support.link.trackable(geometry, "flat", patterns);
                tc.verifyEqual(visibility.is_trackable, margin > 0, ...
                               sprintf('margin %+.2f dB', margin));
            end
        end

        function beamEdgeCutsTrackability(tc)
            % A pattern that is strong to 20 deg and dead beyond it.
            patterns.beam = struct('off_boresight_deg', [0, 20, 20.001, 90], ...
                                   'eirp_dbw', [40, 40, -50, -50]);
            inside = [-28307; 8654; 0];    % about 15.6 deg, clear of the mask
            outside = [0; 29600; 0];       % about 85 deg: also past the body cut
            beside = [-10000; 30000; 0];   % about 66 deg
            satellites_km = cat(3, inside, beside, outside);
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, ...
                                                         satellites_km);
            visibility = gnssL1Support.link.trackable(geometry, ...
                                                      ["beam"; "beam"; "beam"], ...
                                                      patterns);
            tc.verifyEqual(visibility.is_trackable, [true, false, false]);
        end

        function bodyCutRemovesSignalsPast80Degrees(tc)
            % A strong flat pattern still gives no C/N0 at 85 deg.
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, [0; 29600; 0]);
            patterns.flat = TrackableTest.flatPattern(60);
            visibility = gnssL1Support.link.trackable(geometry, "flat", patterns);
            tc.verifyTrue(isnan(visibility.cn0_dbhz));
            tc.verifyFalse(visibility.is_trackable);
        end

        function blockedSatelliteHasNoCn0(tc)
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, ...
                                                         [-29600; 0; 0]);
            patterns.flat = TrackableTest.flatPattern(60);
            visibility = gnssL1Support.link.trackable(geometry, "flat", patterns);
            tc.verifyTrue(isnan(visibility.cn0_dbhz));
        end

        function patternShortOf80DegreesIsAnError(tc)
            % A pattern must cover every angle that can be in view.
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, ...
                                                         [-29600; 0; 0]);
            patterns.short = struct('off_boresight_deg', [0, 60], 'eirp_dbw', [0, 0]);
            call = @() gnssL1Support.link.trackable(geometry, "short", patterns);
            tc.verifyError(call, 'gnssL1:link:trackable:ShortPattern');
        end

        function unknownTypeIsAnError(tc)
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, ...
                                                         [-29600; 0; 0]);
            patterns.flat = TrackableTest.flatPattern(0);
            call = @() gnssL1Support.link.trackable(geometry, "gps_iir", patterns);
            tc.verifyError(call, 'gnssL1:link:trackable:UnknownType');
        end

        function satelliteCountMismatchIsAnError(tc)
            % One transmitter type for each satellite in the geometry.
            satellites = cat(3, [-29600; 0; 0], [20000; 0; 0]);
            geometry = gnssL1Support.link.signalGeometry(tc.receiver_km, satellites);
            patterns.flat = TrackableTest.flatPattern(0);
            call = @() gnssL1Support.link.trackable(geometry, "flat", patterns);
            tc.verifyError(call, 'gnssL1:link:trackable:SatelliteCount');
        end

    end

    methods (Static, Access = private)

        function pattern = flatPattern(eirp_dbw)
            % The same EIRP at every off-boresight angle.
            pattern = struct('off_boresight_deg', [0, 90], ...
                             'eirp_dbw', [eirp_dbw, eirp_dbw]);
        end

    end
end
