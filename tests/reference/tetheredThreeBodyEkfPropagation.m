% Copyright (c) 2026 Andrew Binder

function packed_derivative = tetheredThreeBodyEkfPropagation(normalized_time, ...
                                                             packed_state, model)
    % TETHEREDTHREEBODYEKFPROPAGATION Fixed-scale EKF propagation, a test reference.
    %   Independent fixed-scale rotating implementation of the tethered
    %   three-body propagation. Tests compare the pulsating filter and truth
    %   against it; production code does not use it.
    %
    %   packed_derivative = tetheredThreeBodyEkfPropagation(normalized_time,
    %   packed_state, model) propagates the 18x1 state [p1; p2; p3; v1; v2;
    %   v3] (positions, then velocities; each block 3x1), or, for a 342x1
    %   packed_state [state; P(:)], also its 18x18 covariance P (column-
    %   stacked, same ordering) by the Lyapunov equation eq:lyapunov of
    %   docs/derivations/ekf_equations.tex: P_dot = F*P + P*F' + G*Q*G'.
    %   packed_derivative has the size of packed_state.
    %
    %   Bodies: 1 is the counterweight, 2 the catch mechanism, and 3 the
    %   external payload. Bodies 1 and 2 are coupled by the spring-damper
    %   tether of coa.tether.springDamperAccel, which drives |p2 - p1|
    %   toward L(t) = initial_length + tether_length_rate * normalized_time;
    %   normalized_time must share the origin of the truth model. Body 3
    %   moves under accel_fn alone, so F has no coupling between body 3 and
    %   bodies 1-2.
    %
    %   model fields (nondimensional):
    %     mass_2_fraction     eta = m2 / (m1 + m2); body 1 has 1 - eta.
    %     tether_length_rate  Prescribed rate of change of |p2 - p1|.
    %     accel_fn            Single-body acceleration, [a, da_dp, da_dv] =
    %                         accel_fn(normalized_time, state) with state 6x1
    %                         [position; velocity]; the Jacobians are
    %                         requested only when propagating covariance.
    %     spring_damper       Struct with initial_length, stiffness and damping
    %                         (k = wn^2, c = 2 * zeta * wn).
    %     process_noise       Optional; required for a 342-element
    %                         packed_state. Spectral densities tension_psd,
    %                         transverse_psd, body_3_acceleration_psd and
    %                         common_acceleration_psd (see
    %                         coa.filter.processNoise).
    arguments
        normalized_time (1, 1) double
        packed_state double {mustBeStateVectorLength}
        model (1, 1) struct {mustBeModel}
    end

    propagate_covariance = numel(packed_state) > 18;
    [state_derivative, dynamics_jacobian] = ...
        stateDerivative(normalized_time, packed_state, model, propagate_covariance);
    if ~propagate_covariance
        packed_derivative = state_derivative;
        return
    end
    packed_derivative = [state_derivative; ...
                         covarianceRate(packed_state, model, dynamics_jacobian)];
end

function [state_derivative, dynamics_jacobian] = stateDerivative(normalized_time, ...
                                                                 packed_state, ...
                                                                 model, ...
                                                                 propagate_covariance)
    % STATEDERIVATIVE x_dot = f(t, x), and F = df/dx at fixed time when
    % propagate_covariance is true (otherwise dynamics_jacobian is []).
    mass_2_fraction = model.mass_2_fraction;
    accel_fn = model.accel_fn;
    spring_damper = model.spring_damper;
    reference = coa.tether.linearReference(normalized_time, ...
                                           spring_damper.initial_length, ...
                                           model.tether_length_rate, ...
                                           spring_damper.stiffness, ...
                                           spring_damper.damping);
    dynamics_jacobian = [];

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
            coa.tether.springDamperAccel(normalized_time, state_1, ...
                                         state_2, mass_2_fraction, ...
                                         reference, accel_fn);
        [acceleration_3, ...
         body_3_acceleration_position_jacobian, ...
         body_3_acceleration_velocity_jacobian] = accel_fn(normalized_time, state_3);
    else
        tether_acceleration = ...
            coa.tether.springDamperAccel(normalized_time, state_1, ...
                                         state_2, mass_2_fraction, ...
                                         reference, accel_fn);
        acceleration_3 = accel_fn(normalized_time, state_3);
    end

    state_derivative = [packed_state(coa.util.velocityRows()); ...
                        tether_acceleration; acceleration_3];

    if ~propagate_covariance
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
end

function covariance_derivative = covarianceRate(packed_state, model, dynamics_jacobian)
    % COVARIANCERATE P_dot(:) = F*P + P*F' + G*Q*G' (eq:lyapunov), column-stacked.

    %% Process noise: G*Q*G'

    process_noise_covariance = coa.filter.processNoise(packed_state(1:18), ...
                                                       model.mass_2_fraction, ...
                                                       model.process_noise);

    %% Covariance propagation: P_dot = F*P + P*F' + G*Q*G' (eq:lyapunov)

    covariance = reshape(packed_state(19:end), [18, 18]);
    covariance_derivative = dynamics_jacobian * covariance + ...
                            covariance * dynamics_jacobian' + ...
                            process_noise_covariance;
    covariance_derivative = covariance_derivative(:);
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

function mustBeModel(model)
    % Require the model fields and their types: scalar double eta and length
    % rate, a function handle and a scalar struct spring-damper (and process
    % noise, when given).
    valid = all(isfield(model, {'mass_2_fraction', 'tether_length_rate', ...
                                'accel_fn', 'spring_damper'})) && ...
            isa(model.mass_2_fraction, 'double') && ...
            isscalar(model.mass_2_fraction) && ...
            isa(model.tether_length_rate, 'double') && ...
            isscalar(model.tether_length_rate) && ...
            isa(model.accel_fn, 'function_handle') && ...
            isstruct(model.spring_damper) && isscalar(model.spring_damper) && ...
            (~isfield(model, 'process_noise') || ...
             (isstruct(model.process_noise) && isscalar(model.process_noise)));
    if ~valid
        error('tetheredThreeBodyEkfPropagation:InvalidModel', ...
              ['model needs scalar double mass_2_fraction and tether_length_rate, ', ...
               'function handle accel_fn and scalar struct spring_damper ', ...
               '(and process_noise, if given).']);
    end
end
