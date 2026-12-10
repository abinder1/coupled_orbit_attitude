% Copyright (c) 2026 Andrew Binder

% PHASEFREEFLOQUET Floquet-mode phase-free CR3BP-to-DE440 halo homotopy.
%   Runs the prototype of docs/derivations/phase_free_homotopy_floquet.tex
%   from the same perigee start, span T, mesh and m_sigma as the Euclidean
%   driver (phaseFreeEuclidean.m), with the state metric W_F = Z' D Z of
%   phaseFreeSupport.floquetMetric in place of W = I. Two cases:
%     a  all weights positive, D = diag(d1, s [1, 0.1, 0.1, 10, 0.1]);
%     b  dc = ds = 0, with start pins on the center pair and the stable mode
%        (eq:pff-mode-pins, phaseFreeSupport.floquetPins).
%   d1 equals the Euclidean orbit-mean stiffness h'' W h' (setup.kepler_stiffness),
%   so with the same m_sigma the phase closure time sqrt(m_sigma / d1) / nbar
%   of eq:pfe-slip matches the Euclidean run. The scale s makes the
%   orbit-mean trace of W_F equal to trace(I) = 6, so the cost is comparable
%   with the Euclidean W = I for an isotropic error.
%   Sensitivity cases c and d repeat a and b with s = 1 (no trace scaling).
%   Set FLOQUET_CASES (e.g. "b") before running to select cases. Outputs go to
%   runs/phase_free_homotopy/<timestamp>_floquet_<case>/ (git-ignored).

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(fullfile(root, 'toolbox'), here, ...
        fullfile(root, 'external', 'ephem_integrator', 'toolbox'));
if ~exist('FLOQUET_CASES', 'var')
    FLOQUET_CASES = ["a", "b", "c", "d"];
end

options = phaseFreeSupport.defaultOptions();
fprintf('Building the setup (DE440, halo, mesh, Kepler time)...\n');
setup = phaseFreeSupport.buildSetup(options);
fprintf('Building the Floquet basis (%d samples)...\n', options.fourier_samples);
basis = phaseFreeSupport.floquetBasis(setup.halo, setup.period, setup.mu, ...
                                      'num_samples', options.fourier_samples);
fprintf('kappa(E) %.3g to %.3g, max |Z E - I| %.2e.\n', ...
        basis.diagnostics.kappa_min, basis.diagnostics.kappa_max, ...
        basis.diagnostics.inverse_error);

% Weights: d1 from the phase-closure match, the rest scaled to trace 6.
d1 = setup.kepler_stiffness;
profile = [1, 0.1, 0.1, 10, 0.1];
theta = (0:255) * basis.period / 256;
z = phaseFreeSupport.fourierEval(basis.zfit, theta);
mode_trace = zeros(1, 6);
for k = 1:numel(theta)
    Z = reshape(z(:, k), 6, 6);
    mode_trace = mode_trace + sum(Z.^2, 2)' / numel(theta);
end
s = (6 - d1 * mode_trace(1)) / (profile * mode_trace(2:6)');
if s <= 0
    s = 1;
end
weights_a = [d1, s * profile];
weights_b = weights_a .* [1, 1, 0, 0, 1, 0];

timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
euclidean_result = phaseFreeSupport.floquetFindEuclidean(root);
notes = [sprintf("d1 = orbit-mean h''W h' with W = I = %.6g (phase closure match).", d1)
         sprintf("Mode traces mean |z_i|^2 = %s; s = %.6g gives mean tr W_F = 6.", ...
                 mat2str(mode_trace, 4), s)
         sprintf("m_sigma = %.6g (Euclidean setup, slip_fraction %.3g).", ...
                 setup.m_sigma, options.slip_fraction)];
% Sensitivity cases c and d: the same profile unscaled (s = 1).
weights_c = [d1, profile];
weights_d = weights_c .* [1, 1, 0, 0, 1, 0];
cases = struct('name', {'a', 'b', 'c', 'd'}, ...
               'weights', {weights_a, weights_b, weights_c, weights_d});

for k = 1:numel(cases)
    if ~any(FLOQUET_CASES == string(cases(k).name))
        continue
    end
    folder = fullfile(root, 'runs', 'phase_free_homotopy', ...
                      sprintf('%s_floquet_%s', timestamp, cases(k).name));
    try
        case_run = phaseFreeSupport.floquetRun(setup, basis, cases(k).weights, ...
                                               cases(k).name, ...
                                               'output_folder', folder, ...
                                               'euclidean_result', euclidean_result, ...
                                               'notes', notes);
        fprintf('Case %s: epsilon %.6g, J %.4e. Report: %s\n', cases(k).name, ...
                case_run.result.final.epsilon, case_run.result.final.evaluation.J, ...
                fullfile(folder, 'report.md'));
    catch failure
        fprintf(2, 'Case %s failed: %s\n', cases(k).name, ...
                getReport(failure, 'extended', 'hyperlinks', 'off'));
    end
end
