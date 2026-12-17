% Copyright (c) 2026 Andrew Binder

function combined = joinDiagnostic(first, second)
    % JOINDIAGNOSTIC Join two diagnostic strings with "; ", skipping empty ones.
    %   combined = coa.shooting.internal.joinDiagnostic(first, second) is
    %   first + "; " + second, or the nonempty one of the two (second when
    %   both are empty). The corrector and step judge record their notes in
    %   outcome.stats.diagnostic this way.
    if strlength(first) == 0
        combined = second;
    elseif strlength(second) == 0
        combined = first;
    else
        combined = first + "; " + second;
    end
end
