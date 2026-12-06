% Copyright (c) 2026 Andrew Binder

function packed_derivative = tetheredThreeBodyEkfPropagation(normalized_time, ...
                                                             packed_state, ...
                                                             mass_2_fraction, ...
                                                             tether_length_rate, ...
                                                             accel_fn, ...
                                                             spring_damper, ...
                                                             process_noise)
    % TETHEREDTHREEBODYEKFPROPAGATION Fixed-scale EKF propagation, a test reference.
    %   Independent fixed-scale rotating implementation of the tethered
    %   three-body propagation. Tests compare the pulsating filter and truth
    %   against it; production code does not use it.
    %
    %   packed_derivative = tetheredThreeBodyEkfPropagation(normalized_time, ...
    %       packed_state, mass_2_fraction, tether_length_rate, accel_fn, ...
    %       spring_damper)
    %   propagates the three-body state only. packed_state is the 18x1 state
    %   [p1; p2; p3; v1; v2; v3] (positions, then velocities; each block 3x1)
    %   and packed_derivative is its 18x1 time derivative.
    %
    %   packed_derivative = tetheredThreeBodyEkfPropagation(..., process_noise)
    %   also propagates the 18x18 state covariance P. packed_state is then
    %   342x1, [state; P(:)] (P column-stacked, same state ordering), and
    %   packed_derivative is [state_dot; P_dot(:)]. This implements the
    %   Lyapunov equation (Eq. 5) of derivations/ekf_equations.tex:
    %       P_dot = F*P + P*F' + G*Q*G'.
    %
    %   Bodies: 1 is the counterweight, 2 the catch mechanism, and 3 the
    %   external payload. Bodies 1 and 2 are coupled by the spring-damper
    %   tether of coa.tether.tetherSpringDamperAccel, which drives |p2 - p1|
    %   toward L(t) = initial_length + tether_length_rate * normalized_time;
    %   normalized_time must share the origin of the truth model. Body 3
    %   moves under accel_fn alone, so F has no coupling between body 3 and
    %   bodies 1-2.
    %
    %   Inputs:
    %     normalized_time     Nondimensional time passed to accel_fn; also
    %                         sets L(t).
    %     packed_state        18x1 or 342x1 column vector, described above.
    %     mass_2_fraction     eta = m2 / (m1 + m2); body 1 has mass fraction
    %                         1 - eta.
    %     tether_length_rate  Prescribed rate of change of |p2 - p1|, in
    %                         nondimensional units.
    %     accel_fn            Single-body acceleration following the
    %                         convention [a, da_dp, da_dv] =
    %                         accel_fn(normalized_time, state), with state
    %                         6x1 [position; velocity]. The Jacobians are
    %                         requested only when propagating covariance.
    %     spring_damper       Scalar struct with fields initial_length,
    %                         stiffness, and damping (nondimensional,
    %                         k = wn^2, c = 2 * zeta * wn).
    %     process_noise       Scalar struct of constant spectral densities
    %                         tension_psd, transverse_psd,
    %                         body_3_acceleration_psd, and optional
    %                         common_acceleration_psd (see
    %                         coa.filter.tetheredThreeBodyProcessNoise).
    %                         Required for a 342-element packed_state and
    %                         ignored for an 18-element one.
    %
    %   Output:
    %     packed_derivative   Column vector the same size as packed_state.
    arguments
        normalized_time (1, 1) double
        packed_state double {mustBeStateVectorLength}
        mass_2_fraction (1, 1) double
        tether_length_rate (1, 1) double
        accel_fn (1, 1) function_handle
        spring_damper (1, 1) struct
        process_noise (1, 1) struct = struct()
    end

    propagate_covariance = numel(packed_state) > 18;
    spring_args = {spring_damper.initial_length, tether_length_rate, ...
                   spring_damper.stiffness, spring_damper.damping};

    %% Unpack the state
    state_1 = packed_state(coa.util.bodyRows(1));  % Counterweight
    state_2 = packed_state(coa.util.bodyRows(2));  % Catch mechanism
    state_3 = packed_state(coa.util.bodyRows(3));  % External payload

    %% State propagation: x_dot = f(t, x)
    % Acceleration Jacobians are only evaluated when covariance is propagated.
    if propagate_covariance
        [tether_acceleration, ...
         tether_acceleration_position_jacobian, ...
         tether_acceleration_velocity_jacobian] = ...
            coa.tether.tetherSpringDamperAccel(normalized_time, state_1, ...
                                               state_2, mass_2_fraction, ...
                                               spring_args{:}, accel_fn);
        [acceleration_3, ...
         body_3_acceleration_position_jacobian, ...
         body_3_acceleration_velocity_jacobian] = accel_fn(normalized_time, state_3);
    else
        tether_acceleration = ...
            coa.tether.tetherSpringDamperAccel(normalized_time, state_1, ...
                                               state_2, mass_2_fraction, ...
                                               spring_args{:}, accel_fn);
        acceleration_3 = accel_fn(normalized_time, state_3);
    end

    state_derivative = [packed_state(coa.util.velocityRows()); ...
                        tether_acceleration; acceleration_3];

    if ~propagate_covariance
        packed_derivative = state_derivative;
        return
    end

    %% Linearized dynamics: F = df/dx at fixed time
    % With x = [positions; velocities], F = [0, I; da/dp, da/dv]. Bodies 1-2
    % are coupled through the tether; body 3 is decoupled from them.
    acceleration_position_jacobian = ...
        blkdiag(tether_acceleration_position_jacobian, ...
                body_3_acceleration_position_jacobian);
    acceleration_velocity_jacobian = ...
        blkdiag(tether_acceleration_velocity_jacobian, ...
                body_3_acceleration_velocity_jacobian);

    dynamics_jacobian = [zeros(9), eye(9); ...
                         acceleration_position_jacobian, ...
                         acceleration_velocity_jacobian];

    %% Process noise: G*Q*G'
    noise_fn = @coa.filter.tetheredThreeBodyProcessNoise;
    process_noise_covariance = noise_fn(packed_state(1:18), mass_2_fraction, ...
                                        process_noise);

    %% Covariance propagation: P_dot = F*P + P*F' + G*Q*G' (Eq. 5)
    covariance = reshape(packed_state(19:end), [18, 18]);
    covariance_derivative = dynamics_jacobian * covariance + ...
                            covariance * dynamics_jacobian' + ...
                            process_noise_covariance;

    packed_derivative = [state_derivative; covariance_derivative(:)];
end

function mustBeStateVectorLength(packed_state)
    % Accept the 18-element state or the 342-element state and covariance,
    % as a true column (a size spec such as (:, 1) would reshape rows silently).
    if ~iscolumn(packed_state) || ~ismember(numel(packed_state), [18, 342])
        error('tetheredThreeBodyEkfPropagation:InvalidPackedState', ...
              ['packed_state must be a column vector with 18 (state) or ', ...
               '342 (state and covariance) elements.']);
    end
end
