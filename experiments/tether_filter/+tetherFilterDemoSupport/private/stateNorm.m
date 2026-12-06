% Copyright (c) 2026 Andrew Binder

function value = stateNorm(state_error, rows, config, quantity)
    % STATENORM Convert a state-error norm to km or m/s.
    value = norm(state_error(rows));
    if strcmp(quantity, 'position')
        value = value * config.length_scale;
    else
        value = value * config.length_scale / config.time_scale * 1000;
    end
end
