% Copyright (c) 2026 Andrew Binder

function summary = phaseFreeEuclideanSweep(cases)
    % PHASEFREEEUCLIDEANSWEEP Run phaseFreeEuclidean over several settings.
    %   summary = phaseFreeEuclideanSweep() runs the default cases: the
    %   baseline (2 revolutions, 4 segments per revolution, slip fraction
    %   0.1), longer spans, an m_sigma ablation through slip_fraction
    %   (eq:pfe-slip), a denser mesh and the Gauss-Newton H_dd. Each case is a
    %   struct of phaseFreeEuclidean options plus a name; every case writes
    %   its own folder under runs/phase_free_homotopy/<timestamp>_euclidean_sweep/
    %   and summary.md there tabulates them.
    %   summary = phaseFreeEuclideanSweep(cases) runs the given struct array.
    %   (docs/derivations/phase_free_homotopy_euclidean.tex)
    arguments
        cases (1, :) struct = defaultCases()
    end

    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    folder = fullfile(root, 'runs', 'phase_free_homotopy', ...
                      [timestamp, '_euclidean_sweep']);
    mkdir(folder);
    rows = cell(numel(cases), 1);
    for k = 1:numel(cases)
        options = rmfield(cases(k), 'name');
        names = fieldnames(options);
        for f = numel(names):-1:1
            if isempty(options.(names{f})) && ~strcmp(names{f}, 'm_sigma')
                options = rmfield(options, names{f});
            end
        end
        options.output_folder = fullfile(folder, cases(k).name);
        fprintf('\n===== Case %s =====\n', cases(k).name);
        try
            result = phaseFreeEuclidean(options);
            rows{k} = summarize(cases(k).name, result);
        catch caught
            fprintf('Case %s raised: %s\n', cases(k).name, caught.message);
            rows{k} = sprintf('| %s | error: %s |||||||||||', cases(k).name, ...
                              caught.message);
        end
    end
    summary = strjoin(rows, newline);
    file = fopen(fullfile(folder, 'summary.md'), 'w');
    fprintf(file, '# Phase-free Euclidean sweep\n\n');
    fprintf(file, ['| case | eps=1 | final eps | accepted / attempts | J | ', ...
                   'J sync | max pos err km | sigma range | sigma end | ', ...
                   'min eig H_red | re-prop defect km | fixed-phase J |\n']);
    fprintf(file, '|---|---|---|---|---|---|---|---|---|---|---|---|\n');
    fprintf(file, '%s\n', summary);
    fclose(file);
    fprintf('Sweep summary %s\n', fullfile(folder, 'summary.md'));
end

function row = summarize(name, result)
    if ~isfield(result, 'analysis')
        row = sprintf('| %s | failed before analysis |||||||||||', name);
        return
    end
    a = result.analysis;
    fixed = NaN;
    if a.fixed_phase.available
        fixed = a.fixed_phase.cost_phase_optimal;
    end
    row = sprintf(['| %s | %d | %.6g | %d / %d | %.3e | %.3e | %.1f | ', ...
                   '[%.2e, %.2e] | %.1e | %.3e | %.3f | %.3e |'], ...
                  name, result.converged, result.final.epsilon, ...
                  sum(result.log.accepted), height(result.log), a.cost, ...
                  a.cost_synchronous, a.max_position_error_km, a.sigma_min, ...
                  max(result.final.evaluation.nodes.sigma), a.sigma_end, ...
                  result.history.min_reduced_eig(end), a.defect_position_km, fixed);
end

function cases = defaultCases()
    base = struct('name', '', 'revolutions', [], 'slip_fraction', [], ...
                  'segments_per_revolution', [], 'hdd_mode', '', 'm_sigma', []);
    specs = {'baseline', 2, 0.1, 4, ''
             'rev4', 4, 0.1, 4, ''
             'rev8', 8, 0.1, 4, ''
             'slip003', 2, 0.03, 4, ''
             'slip030', 2, 0.3, 4, ''
             'slip100', 2, 1.0, 4, ''
             'seg8', 2, 0.1, 8, ''
             'gn_hdd', 2, 0.1, 4, 'gauss_newton'};
    cases = repmat(base, 1, size(specs, 1));
    for k = 1:size(specs, 1)
        cases(k).name = specs{k, 1};
        cases(k).revolutions = specs{k, 2};
        cases(k).slip_fraction = specs{k, 3};
        cases(k).segments_per_revolution = specs{k, 4};
        cases(k).hdd_mode = specs{k, 5};
    end
end
