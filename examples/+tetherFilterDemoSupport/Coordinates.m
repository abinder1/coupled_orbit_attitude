% Copyright (c) 2026 Andrew Binder

classdef Coordinates
    % Coordinate selection and fixed-scale reporting maps for the demo.
    methods (Static)

        function pulsating = isPulsating(config)
            % Configurations predating the frame selector remain fixed-scale.
            if ~isfield(config, 'ephemeris_frame')
                pulsating = false;
                return
            end
            switch config.ephemeris_frame
                case "fixed"
                    pulsating = false;
                case "pulsating"
                    pulsating = config.truth_model == "ephemeris";
                otherwise
                    error('tetherFilterDemoSupport:Coordinates:UnknownFrame', ...
                          'Unknown ephemeris frame: %s.', config.ephemeris_frame);
            end
        end

        function jacobian = reportingJacobian(time, config)
            import tetherFilterDemoSupport.*
            if Coordinates.isPulsating(config)
                parameters = config.ephemeris_parameters;
                frame = PulsatingScenario.frameScales(time, parameters);
                map = @coa.frame.pulsatingThreeBodyJacobian;
                jacobian = map(frame.separation, frame.separation_rate, frame.rate);
            else
                jacobian = eye(18);
            end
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
            if ~Coordinates.isPulsating(config)
                rotating = states;
                return
            end
            rotating = zeros(size(states));
            for k = 1:numel(time)
                rotating(:, k) = Coordinates.reportingJacobian(time(k), config) * ...
                                 states(:, k);
            end
        end

        function update = reportingUpdate(update, time, config)
            import tetherFilterDemoSupport.*
            if ~Coordinates.isPulsating(config)
                return
            end
            J = Coordinates.reportingJacobian(time, config);
            update.truth_state = J * update.truth_state;
            update.prior_state = J * update.prior_state;
            update.posterior_state = J * update.posterior_state;
            update.posterior_covariance = J * update.posterior_covariance * J';
            update.gain = J * update.gain;
        end

    end
end
