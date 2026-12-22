% Copyright (c) 2026 Andrew Binder

function layout = variableLayout(count)
    % VARIABLELAYOUT Where each patch quantity sits in the shooting vectors.
    %   layout = coa.shooting.internal.variableLayout(count) describes, for
    %   count >= 2 patches, the coa.shooting.packVariables vector
    %   [states(:); durations(:); epochs(2:end)'] and the rows of the
    %   coa.shooting.continuityConstraints residual. Fields:
    %     states            6-by-count columns of each patch state
    %     durations         1-by-(count - 1) columns of the segment durations
    %     epochs            1-by-count columns of the patch epochs; epochs(1)
    %                       is NaN, as the first epoch is fixed and not packed
    %     variable_count    8 count - 2
    %     state_defects     6-by-(count - 1) rows of each segment's state
    %                       defect x_k(t_k + T_k) - x_{k+1}
    %     epoch_defects     1-by-(count - 1) row of each segment's epoch defect
    %     constraint_count  7 (count - 1)
    %   Implements eq:hh-variables, eq:hh-constraints
    %   (docs/derivations/ephemeris_halo_homotopy.tex).
    arguments
        count (1, 1) double {mustBeInteger, mustBeGreaterThan(count, 1)}
    end

    % Variables: the states, then the durations, then the free epochs.
    variable_count = 8 * count - 2;
    columns = 1:variable_count;
    layout.states = reshape(columns(1:6 * count), 6, count);
    layout.durations = columns(6 * count + (1:count - 1));
    layout.epochs = [NaN, columns(7 * count:end)];
    layout.variable_count = variable_count;

    % Constraints: seven rows per segment, its state defect then its epoch defect.
    segment_rows = reshape(1:7 * (count - 1), 7, count - 1);
    layout.state_defects = segment_rows(1:6, :);
    layout.epoch_defects = segment_rows(7, :);
    layout.constraint_count = 7 * (count - 1);
end
