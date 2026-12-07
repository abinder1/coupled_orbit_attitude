% Copyright (c) 2026 Andrew Binder

function variables = packVariables(patches)
    % PACKVARIABLES Pack patch states, durations, and free epochs.
    %   variables = coa.shooting.packVariables(patches) returns an (8n-2)-by-1
    %   vector for n patches, omitting the fixed first epoch.
    %   Implements eq:hh-variables (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        patches (1, 1) struct
    end

    validateattributes(patches.states, {'double'}, ...
                       {'real', 'finite', '2d', 'nrows', 6}, ...
                       mfilename, 'patches.states');
    count = size(patches.states, 2);
    if count < 2
        error('coa:shooting:packVariables:InvalidPatchCount', ...
              'At least two patches are required.');
    end
    validateattributes(patches.durations, {'double'}, ...
                       {'real', 'finite', 'size', [1, count - 1]}, ...
                       mfilename, 'patches.durations');
    validateattributes(patches.epochs, {'double'}, ...
                       {'real', 'finite', 'size', [1, count]}, ...
                       mfilename, 'patches.epochs');
    validateattributes(patches.start_time, {'double'}, ...
                       {'real', 'finite', 'scalar'}, mfilename, 'patches.start_time');
    if patches.epochs(1) ~= patches.start_time
        error('coa:shooting:packVariables:InconsistentStartTime', ...
              'The first epoch must equal the fixed start time.');
    end
    variables = [patches.states(:); patches.durations(:); patches.epochs(2:end).'];
end
