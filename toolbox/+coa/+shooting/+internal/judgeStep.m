% Copyright (c) 2026 Andrew Binder

function outcome = judgeStep(outcome, old_tangent, corrector_iterations, ...
                             metric, settings)
    % JUDGESTEP Accept or reject a corrected step and set its step factor.
    %   outcome = coa.shooting.internal.judgeStep(outcome, old_tangent,
    %   corrector_iterations, metric, settings) adds accepted, turn (the
    %   tangent turn angle in radians, NaN unless the corrector succeeded)
    %   and factor (the adaptive step factor, NaN otherwise) to a
    %   correctBordered result. A step is accepted unless the corrector
    %   failed or, in adaptive step control, coa.shooting.internal.
    %   adaptiveStepFactor rejects it; corrector_iterations excludes landing
    %   iterations. Diagnostics join outcome.stats.diagnostic.
    %   Implements eq:hh-step-control
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        outcome (1, 1) struct
        old_tangent (:, 1) double
        corrector_iterations (1, 1) double {mustBeInteger, mustBeNonnegative}
        metric (:, 1) double
        settings (1, 1) struct
    end

    outcome.accepted = isempty(outcome.reason);
    outcome.turn = NaN;
    outcome.factor = NaN;
    if ~outcome.accepted
        return
    end

    cosine = old_tangent.' * (metric .* outcome.tangent);
    outcome.turn = acos(max(-1, min(1, cosine)));
    if strcmp(settings.step_control, 'adaptive')
        [outcome.factor, diagnostic, reject] = ...
            coa.shooting.internal.adaptiveStepFactor(corrector_iterations, ...
                                                     outcome.stats.omega, ...
                                                     outcome.turn, settings);
        outcome.stats.diagnostic = ...
            coa.shooting.internal.joinDiagnostic(outcome.stats.diagnostic, diagnostic);
        if reject
            outcome.accepted = false;
            outcome.reason = 'adaptive step factor reached rejection limit';
        end
    end
end
