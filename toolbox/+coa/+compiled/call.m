% Copyright (c) 2026 Andrew Binder

function varargout = call(name, varargin)
    % CALL Run an integration compiled if it can be, else in MATLAB.
    %   [out1, out2, ...] = coa.compiled.call(name, in1, in2, ...) runs the
    %   function coa.compiled.kernel.(name). When coa.compiled.build has compiled
    %   it from the present source, the MEX function runs instead, about a
    %   hundred times faster and with the same results to round-off. The source
    %   is one file either way. Prepared emframe dynamics, given as an input or
    %   inside one, may hold their queries.
    [run, inputs] = coa.compiled.pick(name, varargin);
    [varargout{1:nargout}] = run(inputs{:});
end
