% Copyright (c) 2026 Andrew Binder

function receiver = l1Receiver(epochs_et, parameters)
    % L1RECEIVER The Earth-Moon L1 point at each epoch, placed with DE440.
    %   receiver = gnssL1Support.l1Receiver(epochs_et, parameters) places the
    %   receiver at the CR3BP fraction of the instantaneous Earth-Moon
    %   distance (gnssL1Support.l1Position), passed through
    %   coa.frame.embInertialStates, so the noise study and the filter share
    %   one pulsating frame and one Moon.
    %
    %   Args:
    %     epochs_et: 1-by-T epochs, TDB seconds past J2000 [s].
    %     parameters: ephemeris parameters from coa.sim.loadEphemeris, whose
    %       window covers the epochs.
    %
    %   Returns:
    %     receiver: struct with
    %       receiver_km    3-by-T Earth-centered J2000 position [km]
    %       rotating_axes  3-by-3-by-T Earth-Moon rotating axes in J2000, the
    %                      columns [xhat yhat zhat] of
    %                      emframe.orbit.earthMoonBasis (x Earth to Moon, z
    %                      orbit normal); a J2000 vector v is
    %                      rotating_axes(:, :, k).' * v in rotating axes
    %       mu             Earth-Moon mass ratio of the ephemeris
    %       x_l1           nondimensional rotating-frame x of L1 (Earth at -mu)
    arguments
        epochs_et (1, :) double {mustBeFinite}
        parameters (1, 1) struct
    end

    % L1 and Earth in the pulsating frame, both at rest there.
    mu = coa.orbit.massRatioFromGm(parameters.force);
    x_l1 = gnssL1Support.l1Position(mu);
    scales = parameters.ephemeris.scales;
    tau = (epochs_et - scales.origin_et) / scales.time;
    count = numel(epochs_et);
    l1_pulsating = repmat([x_l1; zeros(5, 1)], 1, count);
    earth_pulsating = repmat([-mu; zeros(5, 1)], 1, count);

    % Both to EMB-centered inertial; their difference is Earth-centered.
    l1_inertial = coa.frame.embInertialStates(tau, l1_pulsating, parameters);
    earth_inertial = coa.frame.embInertialStates(tau, earth_pulsating, parameters);
    receiver.receiver_km = (l1_inertial(1:3, :) - earth_inertial(1:3, :)) * ...
        scales.length;

    % The rotating axes from the Moon's state at each epoch.
    receiver.rotating_axes = zeros(3, 3, count);
    for k = 1:count
        at_epoch = coa.frame.epochParameters(parameters, tau(k));
        moon = at_epoch.ephemeris.moon(tau(k));
        receiver.rotating_axes(:, :, k) = emframe.orbit.earthMoonBasis(moon(:, 1), ...
                                                                       moon(:, 2));
    end
    receiver.mu = mu;
    receiver.x_l1 = x_l1;
end
