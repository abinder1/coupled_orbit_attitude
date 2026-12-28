% Copyright (c) 2026 Andrew Binder

function [h, dh_dstate] = evaluatePlan(plan, state)
    % EVALUATEPLAN Stacked measurements of a state, and their Jacobian.
    %   [h, dh_dstate] = coa.meas.evaluatePlan(plan, state) evaluates the
    %   observations of plan (coa.meas.plan) at the 18x1 state. h is Mx1 and
    %   dh_dstate, computed only when requested, its Mx18 Jacobian; rows and
    %   units are those coa.meas.models documents.
    %   Implements eq:pf-sensor-group-jacobians (docs/derivations/pulsating_filter.tex).
    row_count = size(plan.noise, 1);
    h = zeros(row_count, 1);
    dh_dstate = zeros(row_count, numel(state));
    for k = 1:numel(plan.kinds)
        first_selector = plan.selectors(:, :, 1, k);
        second_selector = plan.selectors(:, :, 2, k);
        first = first_selector * state;
        second = second_selector * state;
        rows = plan.first_rows(k);
        if nargout < 2
            values = observe(plan.kinds(k), first, second);
            h(rows:rows + numel(values) - 1) = values;
            continue
        end

        % Chain rule: dh/dstate = sum_k dh/dinput_k * selector_k.
        [values, d_first, d_second] = observe(plan.kinds(k), first, second);
        last = rows + numel(values) - 1;
        h(rows:last) = values;
        dh_dstate(rows:last, :) = d_first * first_selector + d_second * second_selector;
    end
end

function [values, d_first, d_second] = observe(kind, first, second)
    % One observation and its partials with respect to its input vectors; the
    % second partial is zero for a model of one vector.
    numbers = kinds();
    with_partials = nargout > 1;
    switch kind
        case numbers.angles
            [values, d_first] = oneInput(@coa.meas.angles, first, with_partials);
            d_second = zeros(2, 3);
        case numbers.range
            [values, d_first] = oneInput(@coa.meas.range, first, with_partials);
            d_second = zeros(1, 3);
        case numbers.pnt
            [values, d_first] = oneInput(@coa.meas.pnt, first, with_partials);
            d_second = zeros(3);
        case numbers.angularSize
            [values, d_first, d_second] = ...
                twoInputs(@coa.meas.angularSize, first, second, with_partials);
        case numbers.rangeRate
            [values, d_first, d_second] = ...
                twoInputs(@coa.meas.rangeRate, first, second, with_partials);
        otherwise
            error('coa:meas:evaluatePlan:UnknownKind', ...
                  'The plan holds an unknown measurement model.');
    end
end

function [values, partial] = oneInput(model, input, with_partials)
    % Ask for a partial only when it is needed: some models have none at a
    % point where the measurement itself exists.
    if with_partials
        [values, partial] = model(input);
    else
        values = model(input);
        partial = zeros(numel(values), 3);
    end
end

function [values, d_first, d_second] = twoInputs(model, first, second, with_partials)
    % The same for a model of two vectors.
    if with_partials
        [values, d_first, d_second] = model(first, second);
    else
        values = model(first, second);
        d_first = zeros(1, 3);
        d_second = zeros(1, 3);
    end
end
