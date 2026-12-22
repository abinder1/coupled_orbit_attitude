% Copyright (c) 2026 Andrew Binder

function state = initialState(com_state, eta, tether)
    % INITIALSTATE Initialize two tethered bodies about their center of mass.
    %   state = coa.tether.initialState(com_state, eta, tether) returns
    %   [p1; p2; v1; v2] in the nondimensional CR3BP rotating frame.
    %
    %   com_state is [position; velocity] in that frame. eta is m2 / (m1 + m2).
    %   tether is a 1x1 struct with the nondimensional fields
    %     length       initial tether length
    %     length_rate  its rate
    %     spin_rate    inertial spin rate about +z; the frame rotates about +z
    %                  at rate 1
    %     direction    3x1 unit vector from the center of mass toward body 1;
    %                  used as given, so a vector of another length is an error
    %   Other fields are ignored.
    %   Implements eq:pf-tether-initial-state (docs/derivations/pulsating_filter.tex).
    arguments
        com_state (6, 1) double {mustBeFinite}
        eta (1, 1) double {mustBeFinite, mustBeGreaterThanOrEqual(eta, 0), ...
                           mustBeLessThanOrEqual(eta, 1)}
        tether (1, 1) struct {mustBeInitialTether}
    end
    direction = tether.direction;

    % Spin seen in the rotating frame is the inertial spin minus the frame rate.
    frame_rate = [0; 0; 1];
    relative_spin = tether.spin_rate * [0; 0; 1] - frame_rate;

    % Offsets from the center of mass in inverse mass proportion, and their
    % rates: rotation plus the length change along the direction.
    offset_1 = direction * (eta * tether.length);
    offset_2 = -direction * ((1 - eta) * tether.length);
    velocity_1 = cross(relative_spin, offset_1) + ...
                 eta * tether.length_rate * direction;
    velocity_2 = cross(relative_spin, offset_2) - ...
                 (1 - eta) * tether.length_rate * direction;

    state = coa.util.joinState(com_state(1:3) + [offset_1, offset_2], ...
                               com_state(4:6) + [velocity_1, velocity_2]);
end

function mustBeInitialTether(tether)
    % The length is positive, the rates have either sign, and the direction is
    % a unit column vector.
    coa.validate.mustBeFiniteScalar(tether.length);
    mustBePositive(tether.length);
    coa.validate.mustBeFiniteScalar(tether.length_rate);
    coa.validate.mustBeFiniteScalar(tether.spin_rate);
    validateattributes(tether.direction, {'double'}, {'real', 'size', [3, 1]}, ...
                       'initialState', 'tether.direction');
    coa.validate.mustBeUnitVector(tether.direction);
end
