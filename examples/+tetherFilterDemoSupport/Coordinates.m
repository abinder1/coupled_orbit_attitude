% Copyright (c) 2026 Andrew Binder

classdef Coordinates
    % Maps from the demo's pulsating states to fixed-scale rotating coordinates.
    methods (Static)

        function jacobian = reportingJacobian(time, config)
            import tetherFilterDemoSupport.*
            parameters = config.ephemeris_parameters;
            frame = PulsatingScenario.frameScales(time, parameters);
            map = @coa.frame.pulsatingThreeBodyJacobian;
            jacobian = map(frame.separation, frame.separation_rate, frame.rate);
        end

        function rotating = reportingStates(time, states, config)
            arguments
                time (1, :) double {mustBeReal, mustBeFinite}
                states (18, :) double {mustBeReal, mustBeFinite}
                config (1, 1) struct
            end
            import tetherFilterDemoSupport.*
            if size(states, 2) ~= numel(time)
                error('tetherFilterDemoSupport:Coordinates:SampleCount', ...
                      'Each sample time must have one state.');
            end
            rotating = zeros(size(states));
            for k = 1:numel(time)
                rotating(:, k) = Coordinates.reportingJacobian(time(k), config) * ...
                                 states(:, k);
            end
        end

        function update = reportingUpdate(update, time, config)
            import tetherFilterDemoSupport.*
            J = Coordinates.reportingJacobian(time, config);
            update.truth_state = J * update.truth_state;
            update.prior_state = J * update.prior_state;
            update.posterior_state = J * update.posterior_state;
            update.posterior_covariance = J * update.posterior_covariance * J';
            update.gain = J * update.gain;
        end

    end
end
