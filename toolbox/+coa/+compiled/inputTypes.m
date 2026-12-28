% Copyright (c) 2026 Andrew Binder

function types = inputTypes(name)
    % INPUTTYPES Sizes and classes of an integration's inputs, for MATLAB Coder.
    %   types = coa.compiled.inputTypes(name) is the cell row codegen takes as
    %   -args for coa.compiled.kernel.(name).
    number = coder.typeof(0);
    times = coder.typeof(0, [1, Inf]);
    body = coder.typeof(0, [6, 1]);
    tolerances = structure('relative', number, 'absolute', number);
    dynamics = parametersType();

    switch name
        case "truthRate"
            types = {number, coder.typeof(0, [18, 1]), tetherType(), dynamics};
        case "truthStates"
            types = {times, coder.typeof(0, [18, 1]), tetherType(), dynamics, ...
                     tolerances};
        case "pulsatingStates"
            types = {times, body, dynamics, tolerances};
        case "reportingMaps"
            types = {times, dynamics};
        otherwise
            error('coa:compiled:inputTypes:UnknownKernel', ...
                  'There is no integration named %s.', name);
    end
end

function type = tetherType()
    % coa.sim.internal.truth.tetherModel output.
    number = coder.typeof(0);
    start = structure('length', number, 'rate', number, 'acceleration', number, ...
                      'stiffness', number, 'damping', number);
    type = structure('eta', number, 'start', start);
end

function type = parametersType()
    % coa.compiled.plainParameters output.
    number = coder.typeof(0);
    row = coder.typeof(0, [1, Inf]);
    per_series = coder.typeof(0, [1, 11]);
    attractors = coder.typeof(0, [1, 11], [false, true]);
    scales = structure('length', number, 'time', number, 'velocity', number, ...
                       'acceleration', number, 'jerk', number, 'origin_et', number);
    force = structure('ids', attractors, 'gm', attractors, ...
                      'enable1pn', coder.typeof(true), 'sun_gm', number, ...
                      'earth_gm', number, 'moon_gm', number, ...
                      'speed_of_light', number, 'scales', scales);
    series = structure('coefficients', row, 'starts', row, 'ends', row, ...
                       'first_value', per_series, 'first_granule', per_series, ...
                       'terms', per_series, 'granules', per_series, ...
                       'window', coder.typeof(0, [1, 2]), 'moon_fraction', number, ...
                       'units', coder.typeof(0, [1, 3]));
    type = structure('force', force, 'ephemeris', structure('series', series));
end

function type = structure(varargin)
    % A struct type from field names and types.
    type = coder.newtype('struct', struct(varargin{:}), [1, 1]);
end
