% Copyright (c) 2026 Andrew Binder

function error_m = theoryError(run, omega_n_per_s)
    % THEORYERROR Exact length error of e_ddot + c * e_dot + k * e = 0.
    %   error_m = tetherDynamicsSupport.springDamper.theoryError(run, omega_n_per_s)
    %   starts from one runCases run's sampled initial error and returns the
    %   error [m] at run.hours for omega_n_per_s [1/s]. A zero omega_n_per_s
    %   means no spring and no damper.
    seconds = run.hours * 3600;

    e_0 = run.length_error_m(1);
    e_dot_0 = run.rate_error_mps(1);
    if omega_n_per_s == 0
        error_m = e_0 + e_dot_0 * seconds;
    else
        error_m = (e_0 + (e_dot_0 + omega_n_per_s * e_0) * seconds) .* ...
                  exp(-omega_n_per_s * seconds);
    end
end
