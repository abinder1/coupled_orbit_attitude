% Copyright (c) 2026 Andrew Binder

function [tangent, valid] = normalizeTangent(tangent, metric, report_invalid)
    % NORMALIZETANGENT Scale a continuation tangent to unit metric norm.
    %   tangent = coa.shooting.internal.normalizeTangent(tangent, metric)
    %   divides the [d_unknowns; d_epsilon] tangent by sqrt(t' * diag(metric) * t),
    %   with metric the 0/1 arclength weight, and errors if that norm is zero
    %   or nonfinite. [tangent, valid] = ...(tangent, metric, true) returns
    %   valid = false instead of erroring, with the tangent unchanged.
    %   Implements eq:hh-tangent (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        tangent (:, 1) double
        metric (:, 1) double
        report_invalid (1, 1) logical = false
    end
    magnitude = sqrt(tangent.' * (metric .* tangent));
    valid = isfinite(magnitude) && magnitude > 0 && all(isfinite(tangent));
    if valid
        tangent = tangent / magnitude;
    elseif ~report_invalid
        error('coa:shooting:pseudoArclength:InvalidTangent', ...
              'The tangent has zero or nonfinite metric norm.');
    end
end
