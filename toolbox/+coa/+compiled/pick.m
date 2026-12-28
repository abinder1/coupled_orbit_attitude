% Copyright (c) 2026 Andrew Binder

function [run, inputs] = pick(name, inputs)
    % PICK The function that runs an integration now, with inputs that suit it.
    %   [run, inputs] = coa.compiled.pick(name, inputs) returns the handle run,
    %   which is the MEX function when coa.compiled.build has compiled
    %   coa.compiled.kernel.(name) from the present source, and that function
    %   itself otherwise. inputs is a cell row; for the MEX function, prepared
    %   dynamics in it come back as plain numbers (coa.compiled.plainParameters).
    %   coa.compiled.call is the usual way in. Pick once and keep run where a
    %   MATLAB solver calls it at every step.
    persistent handles
    if isempty(handles)
        handles = struct();
    end
    if ~isfield(handles, name)
        handles.(name).kernel = str2func("coa.compiled.kernel." + name);
        handles.(name).compiled = str2func("coa.compiled.mex." + name);
    end

    run = handles.(name).kernel;
    if coa.compiled.isCurrent()
        [plain, compilable] = plainInputs(inputs);
        if compilable
            run = handles.(name).compiled;
            inputs = plain;
        end
    end
end

function [inputs, compilable] = plainInputs(inputs)
    % Reduce prepared dynamics to numbers. An ephemeris built by hand, or one in
    % km and seconds, has no plain form that was compiled.
    compilable = true;
    for k = 1:numel(inputs)
        if isstruct(inputs{k})
            [inputs{k}, compilable] = plainStruct(inputs{k});
        end
        if ~compilable
            return
        end
    end
end

function [value, compilable] = plainStruct(value)
    % The same for one struct: dynamics itself, or a struct that holds them.
    compilable = true;
    if isfield(value, 'ephemeris')
        compilable = isfield(value.ephemeris, 'series') && ...
                     isfield(value.force, 'scales');
        if compilable
            value = coa.compiled.plainParameters(value);
        end
    elseif isfield(value, 'parameters')
        [value.parameters, compilable] = plainStruct(value.parameters);
    elseif isfield(value, 'model')
        [value.model, compilable] = plainStruct(value.model);
    end
end
