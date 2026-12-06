% Copyright (c) 2026 Andrew Binder

function rotating = pulsatingToRotatingState(pulsating, separation, separation_rate)
    % PULSATINGTOROTATINGSTATE Convert [rho; v] to a rotating-coordinate state.
    %   rotating = coa.frame.pulsatingToRotatingState(pulsating, separation,
    %   separation_rate) maps the pulsating state [rho; v], v = d(rho)/dt,
    %   to [r; dr/dt] with r = separation * rho. All rates use one time unit,
    %   physical or solver-scaled (docs/guides/pulsating_filter_math.md, section 3).
    arguments
        pulsating (6, 1) double {mustBeReal, mustBeFinite}
        separation (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
        separation_rate (1, 1) double {mustBeReal, mustBeFinite}
    end

    rho = pulsating(1:3);
    v = pulsating(4:6);
    rotating = [separation * rho; separation_rate * rho + separation * v];
end
