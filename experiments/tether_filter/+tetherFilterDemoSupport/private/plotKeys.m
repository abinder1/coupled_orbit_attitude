% Copyright (c) 2026 Andrew Binder

function keys = plotKeys()
    % PLOTKEYS Every plot that can be switched between "off", "save", and "show".
    keys = ["prediction_history", "trajectory", "anees", "rmse", ...
            "innovations", ...
            "residuals", "corner", "relative_corner"];
end
