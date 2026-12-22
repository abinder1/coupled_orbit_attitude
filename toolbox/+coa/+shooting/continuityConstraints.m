% Copyright (c) 2026 Andrew Binder

function [constraints, constraint_jacobian, d_depsilon] = ...
        continuityConstraints(variables, epsilon, problem)
    % CONTINUITYCONSTRAINTS Evaluate multiple-shooting continuity constraints.
    %   [c, Dc, dc_depsilon] = coa.shooting.continuityConstraints(variables,
    %   epsilon, problem) propagates each of the n-1 segments of the packed
    %   variables (see coa.shooting.packVariables) and returns the
    %   7(n-1)-by-1 residual c, its sparse 7(n-1)-by-(8n-2) Jacobian Dc and
    %   its epsilon partial. For segment k, rows 7k-6:7k-1 hold the state
    %   defect x_k(t_k + T_k) - x_{k+1} and row 7k the epoch defect
    %   t_k + T_k - t_{k+1}. problem.template supplies the fixed start time
    %   and problem.parameters the prepared emframe dynamics. The optional
    %   problem.options is a struct of coa.shooting.propagateSegment
    %   name-value options (ode, progress_fn). Other fields are ignored, so
    %   a coa.shooting.kktResidual problem can be passed as is.
    %   Implements eq:hh-constraints, eq:hh-constraint-jacobian
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        variables (:, 1) double {mustBeReal, mustBeFinite}
        epsilon (1, 1) double {mustBeReal, mustBeFinite}
        problem (1, 1) struct
    end

    options = struct();
    if isfield(problem, 'options')
        options = problem.options;
    end
    patches = coa.shooting.unpackVariables(variables, problem.template);
    count = size(patches.states, 2);
    layout = coa.shooting.internal.variableLayout(count);
    constraints = zeros(layout.constraint_count, 1);
    if nargout > 1
        constraint_jacobian = spalloc(layout.constraint_count, ...
                                      layout.variable_count, 66 * (count - 1));
        d_depsilon = zeros(layout.constraint_count, 1);
    end

    propagate = @coa.shooting.propagateSegment;
    segment_options = namedargs2cell(options);
    for k = 1:count - 1
        segment = propagate(patches.epochs(k), patches.durations(k), ...
                            patches.states(:, k), epsilon, problem.parameters, ...
                            segment_options{:});

        % Rows and columns of this segment in the packed layout; the first
        % epoch is fixed and has no column.
        state_rows = layout.state_defects(:, k);
        epoch_row = layout.epoch_defects(k);
        current_columns = layout.states(:, k);
        next_columns = layout.states(:, k + 1);
        duration_column = layout.durations(k);
        next_epoch_column = layout.epochs(k + 1);

        constraints(state_rows) = segment.final_state - patches.states(:, k + 1);
        constraints(epoch_row) = patches.epochs(k) + patches.durations(k) - ...
                                 patches.epochs(k + 1);
        if nargout > 1
            constraint_jacobian(state_rows, current_columns) = segment.stm;
            constraint_jacobian(state_rows, next_columns) = -speye(6);
            constraint_jacobian(state_rows, duration_column) = segment.d_dduration;
            constraint_jacobian(epoch_row, duration_column) = 1;
            constraint_jacobian(epoch_row, next_epoch_column) = -1;
            % The first segment starts at the fixed epoch, so it has no start
            % epoch partial.
            if k > 1
                epoch_column = layout.epochs(k);
                constraint_jacobian(state_rows, epoch_column) = segment.d_dstart;
                constraint_jacobian(epoch_row, epoch_column) = 1;
            end
            d_depsilon(state_rows) = segment.d_depsilon;
        end
    end
end
