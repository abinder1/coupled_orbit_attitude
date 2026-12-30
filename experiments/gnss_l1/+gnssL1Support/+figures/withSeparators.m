% Copyright (c) 2026 Andrew Binder

function text = withSeparators(value)
    % WITHSEPARATORS A whole number as text with commas between thousands.
    %   text = gnssL1Support.figures.withSeparators(value) gives 334410 as
    %   "334,410", as the paper prints numbers; sprintf has no such format.
    %
    %   Args:
    %     value: the number, rounded to the nearest whole one.
    %
    %   Returns:
    %     text: the digits with a comma before each group of three.
    arguments
        value (1, 1) double {mustBeFinite}
    end

    digits = sprintf('%.0f', value);
    % A comma after each digit followed by whole groups of three digits.
    text = string(regexprep(digits, '(\d)(?=(\d{3})+$)', '$1,'));
end
