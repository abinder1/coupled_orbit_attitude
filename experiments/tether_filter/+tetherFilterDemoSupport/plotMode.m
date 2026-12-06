% Copyright (c) 2026 Andrew Binder

function mode = plotMode(config, key)
    % PLOTMODE Output mode ("off", "save", or "show") configured for one plot.
    mode = string(config.plot_modes.(key));
end
