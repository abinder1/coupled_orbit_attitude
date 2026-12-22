% Copyright (c) 2026 Andrew Binder

function result = illConditioned(jacobian)
    % ILLCONDITIONED True if a square Jacobian is singular or ill-conditioned.
    %   result = coa.shooting.internal.illConditioned(jacobian) is true when the
    %   1-norm condition estimate (condest) is nonfinite or at least 1/eps.
    %   condest draws random vectors, so the global random stream is restored.
    arguments
        jacobian (:, :) double
    end

    state = rng;
    cleanup = onCleanup(@() rng(state));
    condition = condest(jacobian);
    result = ~isfinite(condition) || condition >= 1 / eps;
end
