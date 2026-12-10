% Copyright (c) 2026 Andrew Binder

function pins = floquetPins(basis, weights, theta_0)
    % FLOQUETPINS Start pins for the zero-weight Floquet modes.
    %   pins = phaseFreeSupport.floquetPins(basis, weights, theta_0) returns
    %   the k-by-6 matrix whose rows are z_i(theta_0)', the rows of
    %   Z(theta_0) = E(theta_0)^-1 for the modes i with weights(i) == 0, so
    %   that the solver's start_pins constraint pins * S(tau_1) = 0 fixes
    %   their starting amplitude. basis comes from
    %   phaseFreeSupport.floquetBasis, weights is the 1-by-6 D diagonal and
    %   theta_0 the (fixed) start phase. Returns zeros(0, 6) if no weight is
    %   zero. The phase and family modes (1, 2) are never pinned here.
    %
    %   Implements eq:pff-mode-pins
    %   (docs/derivations/phase_free_homotopy_floquet.tex).
    arguments
        basis (1, 1) struct
        weights (1, 6) double {mustBeReal, mustBeNonnegative}
        theta_0 (1, 1) double {mustBeReal, mustBeFinite}
    end
    modes = find(weights == 0);
    if any(modes <= 2)
        error('phaseFreeSupport:floquetPins:PhaseOrFamily', ...
              'The phase and family weights d1 and d2 must be positive.');
    end
    Z = reshape(phaseFreeSupport.floquetFourierEval(basis.zfit, theta_0), 6, 6);
    pins = Z(modes, :);
end
