% Copyright (c) 2026 Andrew Binder

function addition = tetherCurvatureCovariance(state, covariance, eta)
    % TETHERCURVATURECOVARIANCE Covariance a flat ellipsoid misses on the tether's arc.
    %   addition = coa.filter.tetherCurvatureCovariance(state, covariance, eta)
    %   returns the 18x18 term to add to a propagated covariance before it is
    %   used. After a long coast the tether's length is known much better than
    %   its direction, so the relative position lies on an arc, while the
    %   covariance describes the arc's tangent. The term is the second moment,
    %   mean included, of the second-order displacement between the two. It
    %   grows with the square of the covariance.
    %
    %   state is the 18x1 estimate [p1; p2; p3; v1; v2; v3], covariance its
    %   18x18 covariance and eta = m2 / (m1 + m2) in (0, 1). Lengths and times
    %   may have any consistent units. The term is split between bodies 1 and
    %   2 by mass, so the pair's center of mass and body 3 keep their
    %   covariance.
    %   Implements eq:pf-curvature-split, with eq:pf-curvature-moment
    %   (docs/derivations/pulsating_filter.tex).
    arguments
        state (18, 1) double
        covariance (18, 18) double
        eta (1, 1) double {mustBeInRange(eta, 0, 1, 'exclusive')}
    end

    % Relative state [d; w] = [p2 - p1; v2 - v1] and its covariance.
    both_halves = eye(2);  % positions, then velocities
    to_relative = kron(both_halves, kron([-1, 1, 0], eye(3)));
    relative_covariance = to_relative * covariance * to_relative';
    forms = displacementForms(to_relative * state);

    % Second moment of the six quadratic forms (eq:pf-curvature-moment).
    form_count = size(forms, 3);
    products = pagemtimes(forms, relative_covariance);
    moment = zeros(form_count);
    for i = 1:form_count
        for j = 1:form_count
            moment(i, j) = trace(products(:, :, i)) * trace(products(:, :, j)) + ...
                           2 * trace(products(:, :, i) * products(:, :, j));
        end
    end

    % Move the ends in opposite directions, the lighter one farther.
    to_bodies = kron(both_halves, kron([-eta; 1 - eta; 0], eye(3)));
    addition = to_bodies * moment * to_bodies';
    addition = (addition + addition') / 2;
end

function forms = displacementForms(relative)
    % DISPLACEMENTFORMS The second-order displacement as six quadratic forms.
    %   forms is 6x6x6: component i of the displacement q of relative = [d; w]
    %   for the error delta is delta' * forms(:, :, i) * delta, with symmetric
    %   pages (eq:pf-curvature-displacement).
    separation = relative(1:3);
    velocity = relative(4:6);
    len = norm(separation);
    direction = separation / len;
    transverse = eye(3) - direction * direction';
    length_rate = direction' * velocity;
    direction_rate = transverse * velocity / len;

    % Tether-coordinate errors as linear functions of delta
    % (eq:pf-tether-coordinate-errors).
    to_length = [direction', zeros(1, 3)];
    to_direction = [transverse / len, zeros(3)];
    to_length_rate = [direction_rate', direction'];
    to_direction_rate = [-(length_rate * transverse / len + ...
                           direction_rate * direction') / len, transverse / len];

    % The radial part is the same quadratic form in every axis.
    turn_squared = to_direction' * to_direction;
    turn_along_motion = to_direction' * direction_rate;
    radial_velocity = length_rate / 2 * turn_squared + ...
                      to_length' * turn_along_motion' + ...
                      len * to_direction' * to_direction_rate;

    forms = zeros(6, 6, 6);
    for axis = 1:3
        forms(:, :, axis) = to_length' * to_direction(axis, :) - ...
                            direction(axis) * len / 2 * turn_squared;
        forms(:, :, axis + 3) = ...
            (to_length_rate' - len / 2 * turn_along_motion) * ...
            to_direction(axis, :) + ...
            to_length' * to_direction_rate(axis, :) - ...
            direction(axis) * radial_velocity;
    end
    forms = (forms + pagetranspose(forms)) / 2;
end
