% Copyright (c) 2026 Andrew Binder

function result = pseudoArclengthDemo()
    % PSEUDOARCLENGTHDEMO Visualize fixed-step continuation through a toy fold.
    %   result = pseudoArclengthDemo() follows epsilon = 4z(1-z) past its
    %   maximum to epsilon = -1. This is a scalar toy, not an ephemeris run.
    %   Clears its local workspace and the command window, and closes figures.
    clear;
    clc;
    close('all');

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(fullfile(root, 'toolbox'));
    options = struct('initial_step', 0.02, 'target', -1);
    [path, log, info] = coa.shooting.pseudoArclength(@foldToy, 0, 0, options);
    if ~info.converged
        error('pseudoArclengthDemo:NotConverged', ...
              'Fold continuation stopped: %s.', info.reason);
    end
    z = [path.unknowns];
    epsilon = [path.epsilon];
    tangent = [path.tangent];
    steps = [path.step];
    residuals = abs(epsilon - 4 * z .* (1 - z));
    fprintf('Toy fold: %d accepted steps, final (z, epsilon) = (%.12f, %.12f)\n', ...
            numel(path) - 1, z(end), epsilon(end));
    fprintf('Maximum toy residual %.3e; tangent epsilon changes sign: %d\n', ...
            max(residuals), any(tangent(2, :) > 0) && any(tangent(2, :) < 0));
    plotFold(z, epsilon, tangent, steps, residuals);
    result = struct('path', path, 'log', log, 'info', info);
end

function [residual, jacobian, partial] = foldToy(z, epsilon)
    residual = epsilon - 4 * z * (1 - z);
    jacobian = sparse(-4 + 8 * z);
    partial = 1;
end

function plotFold(z, epsilon, tangent, steps, residuals)
    fig = figure('Name', 'Pseudo-arclength fold toy', 'Color', 'w');
    layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(layout);
    hold(ax, 'on');
    analytic_z = linspace(0, z(end), 300);
    plot(ax, analytic_z, 4 * analytic_z .* (1 - analytic_z), 'k-', ...
         'DisplayName', 'Exact curve');
    plot(ax, z, epsilon, 'b.', 'DisplayName', 'Accepted points');
    plot(ax, 0.5, 1, 'ro', 'DisplayName', 'Fold');
    plot(ax, z(end), epsilon(end), 'ms', 'DisplayName', 'Target');
    indices = 1:15:numel(z);
    quiver(ax, z(indices), epsilon(indices), 0.09 * tangent(1, indices), ...
           0.09 * tangent(2, indices), 0, 'Color', [0.2, 0.5, 0.2], ...
           'LineWidth', 1, ...
           'DisplayName', 'Oriented tangents');
    grid(ax, 'on');
    xlabel(ax, 'z');
    ylabel(ax, 'epsilon');
    title(ax, 'Traversal through the fold');
    legend(ax, 'Location', 'best');

    ax = nexttile(layout);
    distance = cumsum(steps);
    plot(ax, distance, tangent(2, :), '-');
    yline(ax, 0, 'k:');
    grid(ax, 'on');
    xlabel(ax, 'Cumulative nominal step');
    ylabel(ax, 'Epsilon tangent');
    title(ax, 'Tangent reverses at the fold');

    ax = nexttile(layout);
    plot(ax, 1:numel(steps) - 1, steps(2:end), '-o', 'MarkerSize', 3);
    grid(ax, 'on');
    xlabel(ax, 'Accepted step');
    ylabel(ax, 'Predictor step');
    title(ax, 'Fixed step and shortened landing');

    ax = nexttile(layout);
    floor_value = max(eps, max(residuals) * 1e-3);
    residuals(residuals == 0) = floor_value;
    semilogy(ax, 0:numel(residuals) - 1, residuals, '.-');
    grid(ax, 'on');
    xlabel(ax, 'Accepted point');
    ylabel(ax, 'Absolute residual');
    title(ax, 'Corrected residuals (zeros shown at floor)');
    title(layout, 'Fixed-step pseudo-arclength: scalar fold toy');
end
