% Copyright (c) 2026 Andrew Binder

function options = demoOptions()
    % DEMOOPTIONS Settings for kalmanBucyDemo.
    %   options = kalmanBucySupport.demoOptions() returns a struct:
    %     duration_s            Run length [s]. 30 minutes.
    %     mu                    Classical CR3BP Earth-Moon mass ratio.
    %     noise_sigma_m, noise_tau_s
    %                           Measurement noise PSD per rotating-frame axis
    %                           [x, y, z], the same for every body,
    %                           R = diag(sigma.^2) tau: (10 m)^2 x 10 s,
    %                           equivalent to 10 m fixes every 10 s. There is no
    %                           sampling rate; R is the only sensor parameter.
    %     process_noise_psd     Process-noise PSDs [m^2/s^3], fields as in
    %                           coa.filter.processNoise: the mismatch between
    %                           the CR3BP and the ephemeris. Set here because
    %                           coa.sim.ScenarioConfig's defaults are now
    %                           calibrated for the pulsating-frame filter.
    %     record_step_s         Spacing of the simulated measurement record and
    %                           of the process-noise segments [s]. The record is
    %                           interpolated linearly between samples, and
    %                           both solvers use it as MaxStep.
    %     switch_rate_per_s     Measurement rate lambda_max(H P H' R^-1) at
    %                           which the transient phase ends [1/s].
    %     transient_window_s    Length of the transient comparison arc [s].
    %     steady_window_s       Length of the steady comparison arc, which
    %                           starts at the end of the transient one [s].
    %     comparison_rel_tols   RelTol values of the work-precision sweep.
    %     reference_rel_tol     RelTol of the comparison's reference runs.
    %     transient_split_steps_s, transient_euler_steps_s,
    %     steady_split_steps_s, steady_euler_steps_s
    %                           Step sizes [s] of the split-step and
    %                           Euler-Maruyama runs in each arc; each must
    %                           divide record_step_s.
    %     monte_carlo_runs      Independent runs for the consistency check.
    %     seed                  rng seed for all random draws.
    %     output_folder         Where figures and the report are written.
    options.duration_s = 30 * 60;
    options.mu = 0.012150585609624;
    options.noise_sigma_m = [10, 10, 10];
    options.noise_tau_s = 10;

    % Frozen on purpose: the values the report was computed with. The first two
    % also stand in coa.sim.internal.estimate.calibratedProcessNoise; don't
    % follow recalibrations made there.
    options.process_noise_psd = struct('tension_psd', 5.05351136458e-7, ...
                                       'transverse_psd', 4.23983572528e-10, ...
                                       'body_3_acceleration_psd', 2.9859779473e-6, ...
                                       'common_acceleration_psd', 1.21667263907e-6);
    options.record_step_s = 1;
    options.switch_rate_per_s = 1;
    options.transient_window_s = 60;
    options.steady_window_s = 600;
    options.comparison_rel_tols = [1e-6, 1e-8, 1e-10, 1e-12];
    options.reference_rel_tol = 1e-13;
    options.transient_split_steps_s = [1, 0.5, 0.25, 0.125];
    options.transient_euler_steps_s = 1 / 16;
    options.steady_split_steps_s = [1, 0.5, 0.25];
    options.steady_euler_steps_s = [1, 0.5, 0.25, 0.125];
    options.monte_carlo_runs = 100;
    options.seed = 1;
    root = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..');
    options.output_folder = fullfile(root, 'runs', 'kalmanBucyDemo', ...
                                     char(datetime('now', 'Format', ...
                                                   'yyyyMMdd_HHmmss')));
end
