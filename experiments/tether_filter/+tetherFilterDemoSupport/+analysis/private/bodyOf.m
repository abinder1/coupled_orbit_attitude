% Copyright (c) 2026 Andrew Binder

function body = bodyOf(index)
    % BODYOF Body (1-3) that owns an index of the 18-element state.
    body = mod(floor((index - 1) / 3), 3) + 1;
end
