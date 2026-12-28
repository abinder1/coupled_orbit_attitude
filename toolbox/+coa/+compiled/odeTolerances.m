% Copyright (c) 2026 Andrew Binder

function tolerances = odeTolerances(ode_options)
    % ODETOLERANCES The two tolerances of an odeset struct.
    %   tolerances = coa.compiled.odeTolerances(ode_options) returns fields relative
    %   (RelTol) and absolute (AbsTol), both scalar, as the integrations of
    %   coa.compiled take them. Those honor nothing else, so any other option
    %   that is set is an error, not ignored.
    arguments
        ode_options (1, 1) struct
    end

    names = string(fieldnames(ode_options))';
    others = names(~ismember(names, ["RelTol", "AbsTol"]));
    for name = others
        if ~isempty(ode_options.(name))
            error('coa:compiled:odeTolerances:UnsupportedOption', ...
                  'Only RelTol and AbsTol can be set here, not %s.', name);
        end
    end
    tolerances = struct('relative', odeget(ode_options, 'RelTol', 1e-3), ...
                        'absolute', odeget(ode_options, 'AbsTol', 1e-6));
    validateattributes(tolerances.relative, {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, mfilename, 'RelTol');
    validateattributes(tolerances.absolute, {'double'}, ...
                       {'real', 'finite', 'scalar', 'positive'}, mfilename, 'AbsTol');
end
