% Copyright (c) 2026 Andrew Binder

function [state_defect, position_m] = segmentDefect(end_state, next_state, ...
                                                    end_time, parameters, ...
                                                    length_scale)
    % SEGMENTDEFECT Continuity defect between a propagated segment and the next patch.
    %   [state_defect, position_m] = ephemerisHaloSupport.segmentDefect(
    %   end_state, next_state, end_time, parameters, length_scale) compares a
    %   segment's propagated end_state with the next patch's next_state, both
    %   6-by-1 pulsating at solver time end_time. state_defect is
    %   end_state - next_state in solver units; position_m is their
    %   EMB-inertial position gap in meters, with length_scale the solver
    %   length unit in km.
    state_defect = end_state - next_state;
    inertial = coa.frame.embInertialStates([end_time, end_time], ...
                                           [end_state, next_state], parameters);
    position_m = norm(inertial(1:3, 1) - inertial(1:3, 2)) * length_scale * ...
                 coa.util.metersPerKilometer();
end
