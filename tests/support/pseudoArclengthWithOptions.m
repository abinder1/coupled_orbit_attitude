% Copyright (c) 2026 Andrew Binder

function varargout = pseudoArclengthWithOptions(residual_fn, unknowns, epsilon, options)
    % PSEUDOARCLENGTHWITHOPTIONS Call pseudoArclength with a struct of options.
    %   [points, attempts, info] = pseudoArclengthWithOptions(residual_fn, unknowns,
    %   epsilon, options) passes each field of options to
    %   coa.shooting.pseudoArclength as a name-value pair and returns its
    %   outputs unchanged.
    arguments_cell = namedargs2cell(options);
    [varargout{1:nargout}] = coa.shooting.pseudoArclength(residual_fn, unknowns, ...
                                                          epsilon, arguments_cell{:});
end
