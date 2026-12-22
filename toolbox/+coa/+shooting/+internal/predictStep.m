% Copyright (c) 2026 Andrew Binder

function prediction = predictStep(previous, tangent, step, target)
    % PREDICTSTEP Pseudo-arclength predictor, shortened to land on the target.
    %   prediction = coa.shooting.internal.predictStep(previous, tangent,
    %   step, target) steps from the accepted [z; epsilon] point previous
    %   along its unit tangent. If the predictor reaches or passes the target
    %   epsilon, the step is shortened so its epsilon lands exactly on it.
    %   prediction has fields previous, old_tangent (tangent), step,
    %   predicted ([z; epsilon]) and landing (true when shortened to the
    %   target), as coa.shooting.internal.correctBordered takes them.
    arguments
        previous (:, 1) double
        tangent (:, 1) double
        step (1, 1) double
        target (1, 1) double
    end

    epsilon = previous(end);
    predicted = previous + step * tangent;
    landing = (epsilon - target) * (predicted(end) - target) <= 0 && ...
              predicted(end) ~= epsilon;
    if landing
        step = (target - epsilon) / tangent(end);
        predicted = previous + step * tangent;
    end
    prediction = struct('previous', previous, 'old_tangent', tangent, ...
                        'step', step, 'predicted', predicted, 'landing', landing);
end
