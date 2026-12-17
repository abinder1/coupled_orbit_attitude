% Copyright (c) 2026 Andrew Binder

function error_m = theoryError(result, omega_n_per_s)
    % THEORYERROR Exact length error of the critically damped tether.
    %   error_m = tetherDynamicsSupport.springDamper.theoryError(result, omega_n_per_s)
    %   starts from one runCases result's sampled initial error and returns the
    %   error [m] at result.hours for omega_n_per_s [1/s]. It solves only the
    %   critically damped case, e_ddot + 2 * omega_n * e_dot + omega_n^2 * e = 0
    %   (k = omega_n^2, c = 2 * omega_n); a zero omega_n_per_s means no spring
    %   and no damper, so the error drifts as e_0 + e_dot_0 * t.
    seconds = result.hours * coa.util.secondsPerHour();

    e_0 = result.length_error_m(1);
    e_dot_0 = result.rate_error_mps(1);
    if omega_n_per_s == 0
        error_m = e_0 + e_dot_0 * seconds;
    else
        error_m = (e_0 + (e_dot_0 + omega_n_per_s * e_0) * seconds) .* ...
                  exp(-omega_n_per_s * seconds);
    end
end
