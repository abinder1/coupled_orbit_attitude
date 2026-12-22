% Copyright (c) 2026 Andrew Binder

function [tangent, reason] = landingTangent(jacobian, partial, previous, metric, ...
                                            settings)
    % LANDINGTANGENT Unit tangent at a point corrected onto the target epsilon.
    %   [tangent, reason] = coa.shooting.internal.landingTangent(jacobian,
    %   partial, previous, metric, settings) solves the bordered system with
    %   the sparse d_unknowns jacobian, the d_epsilon partial and the previous
    %   unit tangent as the border row, then normalizes in the 0/1 metric.
    %   reason is '' on success. settings holds the coa.shooting.pseudoArclength
    %   options; in fixed step control a zero tangent norm is an error.
    %   Implements eq:hh-tangent (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        jacobian (:, :) double
        partial (:, 1) double
        previous (:, 1) double
        metric (:, 1) double
        settings (1, 1) struct
    end

    bordered = [jacobian, sparse(partial); sparse((metric .* previous).')];
    tangent = [];
    reason = '';
    if coa.shooting.internal.illConditioned(bordered)
        reason = 'singular or ill-conditioned landing tangent';
        return
    end
    tangent = bordered \ [zeros(numel(previous) - 1, 1); 1];
    adaptive = strcmp(settings.step_control, 'adaptive');
    [tangent, valid] = ...
        coa.shooting.internal.normalizeTangent(tangent, metric, adaptive);
    if ~valid
        reason = 'zero or nonfinite landing tangent metric';
    end
end
