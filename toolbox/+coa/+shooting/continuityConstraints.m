% Copyright (c) 2026 Andrew Binder

function [constraints, constraint_jacobian, d_depsilon] = ...
        continuityConstraints(variables, epsilon, template, parameters, options)
    % CONTINUITYCONSTRAINTS Evaluate multiple-shooting continuity constraints.
    %   [c, Dc, dc_depsilon] = coa.shooting.continuityConstraints(variables,
    %   epsilon, template, parameters, options) returns state and epoch
    %   continuity residuals, their sparse Jacobian, and their epsilon partial.
    %   options is a struct of coa.shooting.propagateSegment name-value
    %   options (ode, epoch_step).
    %   Implements eq:hh-constraints, eq:hh-constraint-jacobian
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        variables (:, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        template (1, 1) struct
        parameters (1, 1) struct
        options (1, 1) struct = struct()
    end
    patches = coa.shooting.unpackVariables(variables, template);
    count = size(patches.states, 2);
    constraints = zeros(7 * (count - 1), 1);
    if nargout > 1
        constraint_jacobian = spalloc(7 * (count - 1), 8 * count - 2, ...
                                      66 * (count - 1));
        d_depsilon = zeros(7 * (count - 1), 1);
    end
    propagate = @coa.shooting.propagateSegment;
    segment_options = namedargs2cell(options);
    for k = 1:count - 1
        segment = propagate(patches.epochs(k), patches.durations(k), ...
                            patches.states(:, k), epsilon, parameters, ...
                            segment_options{:});
        state_rows = 7 * (k - 1) + (1:6);
        epoch_row = 7 * k;
        current_columns = 6 * (k - 1) + (1:6);
        next_columns = 6 * k + (1:6);
        duration_column = 6 * count + k;
        next_epoch_column = 7 * count + k - 1;
        constraints(state_rows) = segment.final_state - patches.states(:, k + 1);
        constraints(epoch_row) = patches.epochs(k) + patches.durations(k) - ...
                                 patches.epochs(k + 1);
        if nargout > 1
            constraint_jacobian(state_rows, current_columns) = segment.stm;
            constraint_jacobian(state_rows, next_columns) = -speye(6);
            constraint_jacobian(state_rows, duration_column) = segment.d_dduration;
            constraint_jacobian(epoch_row, duration_column) = 1;
            constraint_jacobian(epoch_row, next_epoch_column) = -1;
            if k > 1
                epoch_column = 7 * count + k - 2;
                constraint_jacobian(state_rows, epoch_column) = segment.d_dstart;
                constraint_jacobian(epoch_row, epoch_column) = 1;
            end
            d_depsilon(state_rows) = segment.d_depsilon;
        end
    end
end
