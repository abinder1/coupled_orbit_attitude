% Copyright (c) 2026 Andrew Binder

function outcome = polishLanding(outcome, old_tangent, evaluator, metric, settings)
    % POLISHLANDING Polish a landing point at fixed epsilon = target.
    %   outcome = coa.shooting.internal.polishLanding(outcome, old_tangent,
    %   evaluator, metric, settings) runs coa.shooting.newtonCorrect from
    %   the corrected point of a correctBordered result at the target
    %   epsilon, to settings.landing_tolerance where that is tighter than
    %   settings.residual_tolerance, then recomputes the unit tangent there, bordered by
    %   old_tangent. evaluator.raw is the residual and evaluator.checked its
    %   checked form (coa.shooting.internal.checkedResidual). The landing
    %   iterations are added to outcome.iterations and residual_norm becomes
    %   the polished one. reason is set on failure, a point that cannot be
    %   propagated (trialFailureReason) included.
    arguments
        outcome (1, 1) struct
        old_tangent (:, 1) double
        evaluator (1, 1) struct
        metric (:, 1) double
        settings (1, 1) struct
    end

    target = settings.target;
    residual_tolerance = min(settings.residual_tolerance, settings.landing_tolerance);
    tolerances = {'residual_tolerance', residual_tolerance, ...
                  'step_tolerance', settings.step_tolerance};
    try
        [landed, landing_info] = ...
            coa.shooting.newtonCorrect(evaluator.raw, outcome.corrected(1:end - 1), ...
                                       target, tolerances{:});
    catch problem
        outcome.reason = trialFailureReason(problem);
        return
    end
    outcome.iterations = outcome.iterations + landing_info.iterations;
    outcome.residual_norm = landing_info.final_residual;
    if ~landing_info.converged
        outcome.reason = ['landing: ', landing_info.reason];
        return
    end

    outcome.corrected = [landed; target];
    [~, jacobian, partial] = evaluator.checked(landed, target);
    [outcome.tangent, outcome.reason] = ...
        coa.shooting.internal.landingTangent(jacobian, partial, old_tangent, ...
                                             metric, settings);
end
