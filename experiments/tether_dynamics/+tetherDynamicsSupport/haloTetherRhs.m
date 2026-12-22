% Copyright (c) 2026 Andrew Binder

function sv_dot = haloTetherRhs(t, sv, eta, length_dot, accel_fn, spring_damper)
    % HALOTETHERRHS Time derivative of the halo demo's two-mass tether state.
    %   sv_dot = tetherDynamicsSupport.haloTetherRhs(t, sv, eta, length_dot, ...
    %       accel_fn, spring_damper)
    %   sv = [p_cw; p_cm; v_cw; v_cm] [12 x 1], nondimensional CR3BP
    %   rotating frame; eta is the catch mechanism's mass fraction, length_dot
    %   the prescribed reel rate (nondimensional), accel_fn the single-particle
    %   acceleration and spring_damper the coa.sim.ScenarioConfig gains. The
    %   tether model returns the stacked accelerations [a_cw; a_cm] of the
    %   critically damped spring-damper (coa.tether.springDamperAccel).

    % Per-mass [position; velocity] from the stacked state.
    [positions, velocities] = coa.util.splitState(sv);
    x_cw = [positions(:, 1); velocities(:, 1)];
    x_cm = [positions(:, 2); velocities(:, 2)];

    a = coa.tether.springDamperAccel(t, x_cw, x_cm, eta, ...
                                     spring_damper.initial_length, ...
                                     length_dot, ...
                                     spring_damper.stiffness, ...
                                     spring_damper.damping, accel_fn);

    sv_dot = coa.util.joinState(velocities, reshape(a, 3, 2));
end
