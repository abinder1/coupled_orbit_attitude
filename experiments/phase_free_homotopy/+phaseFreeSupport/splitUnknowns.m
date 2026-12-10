% Copyright (c) 2026 Andrew Binder

function [states, phase, gamma, beta] = splitUnknowns(setup, unknowns, start_pins)
    % SPLITUNKNOWNS Split the phase-free KKT unknown vector into its parts.
    %   [states, phase, gamma, beta] = phaseFreeSupport.splitUnknowns(setup,
    %   unknowns, start_pins) returns the 6n segment start states, the nq
    %   phase nodes d (eq:pfe-variables), the 6(n-1) continuity multipliers
    %   and one multiplier per row of the k-by-6 start_pins.
    arguments
        setup (1, 1) struct
        unknowns (:, 1) double
        start_pins (:, 6) double = zeros(0, 6)
    end

    nx = 6 * setup.n;
    nd = setup.n * setup.q;
    nc = 6 * (setup.n - 1);
    np = size(start_pins, 1);
    if numel(unknowns) ~= nx + nd + nc + np
        error('phaseFreeSupport:splitUnknowns:InvalidSize', ...
              'Expected %d unknowns, got %d.', nx + nd + nc + np, numel(unknowns));
    end
    states = unknowns(1:nx);
    phase = unknowns(nx + 1:nx + nd);
    gamma = unknowns(nx + nd + 1:nx + nd + nc);
    beta = unknowns(nx + nd + nc + 1:end);
end
