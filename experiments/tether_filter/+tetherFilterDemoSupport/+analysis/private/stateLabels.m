% Copyright (c) 2026 Andrew Binder

function labels = stateLabels()
    % STATELABELS Short labels p<body><axis> and v<body><axis> in state-vector order.
    axes_names = ["x", "y", "z"];
    labels = strings(1, 18);
    for index = 1:18
        kind = "p";
        if index > 9
            kind = "v";
        end
        labels(index) = kind + bodyOf(index) + ...
                        axes_names(mod(index - 1, 3) + 1);
    end
end
