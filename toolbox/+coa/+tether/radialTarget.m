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
        frame (1, 1) struct {coa.validate.mustBeRadialFrame}
        reference (1, 1) struct {coa.validate.mustBeRadialReference}
    end

    target = coa.tether.internal.radialLaw(relative, frame, reference);
end
