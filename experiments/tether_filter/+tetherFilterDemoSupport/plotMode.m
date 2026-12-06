% Copyright (c) 2026 Andrew Binder

function mode = plotMode(options, key)
    % PLOTMODE Output mode ("off", "save", or "show") configured for one plot.
    mode = string(options.plot_modes.(key));
end
