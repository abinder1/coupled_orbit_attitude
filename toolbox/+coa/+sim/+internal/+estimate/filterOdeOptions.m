% Copyright (c) 2026 Andrew Binder

function options = filterOdeOptions(packed, duration, eta, process_noise)
    % FILTERODEOPTIONS Tolerances for one propagation segment of the filter.
    %   options = coa.sim.internal.estimate.filterOdeOptions(packed, ...
    %       duration, eta, process_noise)
    % packed is the 342x1 [x; P(:)] at the segment's start and duration the
    % segment's length in solver time. eta and process_noise are as in
    % coa.filter.processNoise. options is an odeset struct.
    %
    % RelTol and the state's AbsTol are the truth's. The AbsTol of covariance
    % entry (i, j) is RelTol * s(i) * s(j), with s the sigmas to expect by the
    % segment's end, but at least the square of the state's AbsTol. That floor
    % alone is too tight: many entries start at exactly 0 beside much larger
    % ones, whose round-off exceeds it, and ode113 then takes many times the
    % steps the dynamics need.
    arguments
        packed (342, 1) double
        duration (1, 1) double {mustBePositive}
        eta (1, 1) double
        process_noise (1, 1) struct
    end

    [state, covariance] = coa.filter.unpackStateCovariance(packed);
    options = coa.sim.internal.truth.odeOptions();

    % The noise settings were checked by coa.sim.internal.estimate.filterModel.
    line_of_sight = state(coa.util.positionRows(2)) - state(coa.util.positionRows(1));
    noise = coa.filter.internal.noiseCovariance(line_of_sight / norm(line_of_sight), ...
                                                eta, process_noise);
    s = expectedSigmas(diag(covariance), duration, diag(noise));
    % The square of the state's tolerance is the floor, for sigmas that start at
    % 0 and grow in a way expectedSigmas leaves out, such as an error the spin
    % turns from one axis into another. Without it ode113 can get stuck.
    covariance_tolerance = max(options.RelTol * (s * s'), options.AbsTol^2);
    state_tolerance = options.AbsTol * ones(size(state));
    options = odeset(options, 'AbsTol', [state_tolerance; covariance_tolerance(:)]);
end

function sigmas = expectedSigmas(variances, duration, noise)
    % EXPECTEDSIGMAS Rough 18x1 sigmas after coasting for duration.
    %   variances and noise are the 18x1 diagonals of the covariance and of the
    %   noise covariance per solver time. Velocity errors and noise carry into
    %   position as for a body moving freely, and position errors into velocity
    %   at a rate of 1 in solver units, the size of the frame's rotation. The
    %   tether's faster exchange, at its spin rate, is left out: it only makes
    %   the tolerance tighter. A sigma that starts at 0 thus gets a size it will
    %   grow to; only the order of magnitude matters.
    position = coa.util.positionRows();
    velocity = coa.util.velocityRows();
    grown = zeros(size(variances));
    grown(position) = variances(position) + duration^2 * variances(velocity) + ...
                      duration^3 / 3 * noise(velocity);
    grown(velocity) = variances(velocity) + duration^2 * variances(position) + ...
                      duration * noise(velocity);
    sigmas = sqrt(grown);
end
