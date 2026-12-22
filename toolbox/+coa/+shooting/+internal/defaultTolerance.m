% Copyright (c) 2026 Andrew Binder

function tolerance = defaultTolerance(kind)
    % DEFAULTTOLERANCE Default convergence tolerance of the shooting correctors.
    %   tolerance = coa.shooting.internal.defaultTolerance(kind) returns the
    %   default shared by newtonCorrect, pseudoArclength and continueHomotopy:
    %   kind "residual" gives 1e-11 (residual infinity norm) and "step" gives
    %   1e-10 (correction step norm), both in the units of the unknowns.
    arguments
        kind (1, 1) string {mustBeMember(kind, ["residual", "step"])}
    end

    if kind == "residual"
        tolerance = 1e-11;
    else
        tolerance = 1e-10;
    end
end
