% Copyright (c) 2026 Andrew Binder

function patches = unpackVariables(variables, template)
    % UNPACKVARIABLES Unpack shooting variables using a fixed first epoch.
    %   patches = coa.shooting.unpackVariables(variables, template) inverts
    %   coa.shooting.packVariables: variables is the (8n-2)-by-1 vector and
    %   template a patch struct with n patches that supplies the fixed
    %   start_time. Other template fields are kept as reference metadata;
    %   kepler_times, if present, are not recomputed for the unpacked states.
    %   Implements eq:hh-variables (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        variables (:, 1) double {mustBeReal, mustBeFinite}
        template (1, 1) struct
    end

    reference = coa.shooting.packVariables(template);
    if numel(variables) ~= numel(reference)
        error('coa:shooting:unpackVariables:InvalidSize', ...
              'The variable vector must have %d elements.', numel(reference));
    end

    % Layout: states in 1:6n, durations in 6n+1:7n-1, free epochs in 7n:8n-2.
    count = size(template.states, 2);
    patches = template;
    patches.states = reshape(variables(1:6 * count), 6, count);
    patches.durations = variables(6 * count + (1:count - 1)).';
    first_epoch = coa.shooting.internal.epochColumn(count, 2);
    patches.epochs = [template.start_time, variables(first_epoch:end).'];
end
