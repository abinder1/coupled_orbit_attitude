% Copyright (c) 2026 Andrew Binder

function target = radialTarget(relative, frame, reference)
    % RADIALTARGET Evaluate the dimensional radial control law.
    %   target = coa.tether.radialTarget(relative, frame, reference)
    % relative is [rho2-rho1; v2-v1], with v = d(rho)/dt. The frame,
    % reference and target use one consistent length/time system, either
    % physical or fixed-scaled.
    %
    % frame fields: separation, separation_rate. reference fields: length,
    % rate, acceleration, stiffness, damping, at this epoch (as
    % coa.tether.linearReference returns). Other fields are ignored.
    %
    % target is a 1x1 struct with fields
    %   desired_accel     spring-damper target for the dimensional length
    %                     acceleration
    %   tether_length     dimensional length separation * |rho2-rho1|
    %   tether_rate       its rate
    %   pulsating_length  |rho2-rho1|
    %   pulsating_rate    its rate
    %   direction         3x1 unit vector from body 1 to body 2
    %   Implements eq:pf-tether-dimensional-length, eq:pf-spring-damper-target,
    %   eq:pf-scaled-tether (docs/derivations/pulsating_filter.tex).
    arguments
        relative (6, 1) double {mustBeReal, mustBeFinite}
        frame (1, 1) struct {mustBeRadialFrame}
        reference (1, 1) struct {mustBeRadialReference}
    end

    d = relative(1:3);
    w = relative(4:6);
    pulsating_length = norm(d);
    if pulsating_length == 0
        error('coa:tether:radialTarget:Coincident', ...
              'Tether endpoints must be distinct.');
    end

    direction = d / pulsating_length;
    pulsating_rate = dot(direction, w);

    % Dimensional length = separation * pulsating length, and its product rule.
    tether_length = frame.separation * pulsating_length;
    tether_rate = frame.separation_rate * pulsating_length + ...
                  frame.separation * pulsating_rate;

    desired_accel = reference.acceleration - ...
                    reference.stiffness * (tether_length - reference.length) - ...
                    reference.damping * (tether_rate - reference.rate);

    target = struct('desired_accel', desired_accel, ...
                    'tether_length', tether_length, ...
                    'tether_rate', tether_rate, ...
                    'pulsating_length', pulsating_length, ...
                    'pulsating_rate', pulsating_rate, ...
                    'direction', direction);
end

function mustBeRadialFrame(frame)
    % The Earth-Moon separation is positive; its rate may have either sign.
    mustBeFiniteScalar(frame.separation);
    mustBePositive(frame.separation);
    mustBeFiniteScalar(frame.separation_rate);
end

function mustBeRadialReference(reference)
    % The reference length is positive and the gains are nonnegative.
    mustBeFiniteScalar(reference.length);
    mustBePositive(reference.length);
    mustBeFiniteScalar(reference.rate);
    mustBeFiniteScalar(reference.acceleration);
    mustBeFiniteScalar(reference.stiffness);
    mustBeNonnegative(reference.stiffness);
    mustBeFiniteScalar(reference.damping);
    mustBeNonnegative(reference.damping);
end

function mustBeFiniteScalar(value)
    % A real, finite double scalar; integer types would round the law silently.
    mustBeA(value, 'double');
    mustBeScalarOrEmpty(value);
    mustBeNonempty(value);
    mustBeReal(value);
    mustBeFinite(value);
end
