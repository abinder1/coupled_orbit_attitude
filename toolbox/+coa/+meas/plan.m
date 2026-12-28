% Copyright (c) 2026 Andrew Binder

function numbers = plan(sensors, meas_covs)
    % PLAN Selected measurements as plain numbers, for coa.meas.evaluatePlan.
    %   numbers = coa.meas.plan(sensors, meas_covs) lists the observations of the
    %   sensor groups named in sensors, in the order and with the noise that
    %   coa.meas.models documents. It is a scalar struct of numbers, with no text
    %   or function handles, so a run that evaluates it many times reads the
    %   sensor table once, and MATLAB Coder can compile that run:
    %     kinds       1xN number of each observation's model (private/kinds.m)
    %     first_rows  1xN row of the stacked measurement each one starts at
    %     selectors   3x18x2xN matrices that pick each one's one or two input
    %                 vectors out of the 18x1 state (zero when it has one)
    %     noise       MxM block-diagonal noise covariance of the M rows
    %     angle_rows  Kx1 rows that hold angles
    %   Without meas_covs, noise is zero; with it, the covariances are checked.
    arguments
        sensors string = coa.meas.sensorNames()
        meas_covs struct {mustBeScalarOrEmpty} = struct([])
    end

    catalog = sensorTable();
    [groups, angle_rows] = coa.meas.groups(sensors);
    chosen = ismember([catalog.name], string({groups.name}));
    observations = [catalog(chosen).observations];
    count = numel(observations);
    row_counts = zeros(1, count);
    model_kinds = zeros(1, count);
    kind_numbers = kinds();
    selectors = zeros(3, coa.util.stateLength(), 2, count);
    noise = zeros(0, 0);
    for k = 1:count
        entry = observations(k);
        row_counts(k) = entry.rows;
        model_kinds(k) = kind_numbers.(entry.primitive);
        for input = 1:numel(entry.selectors)
            selectors(:, :, input, k) = entry.selectors{input};
        end
        noise = blkdiag(noise, ...
                        requireCovariance(meas_covs, entry.covariance, entry.rows));
    end
    numbers = struct('kinds', model_kinds, ...
                     'first_rows', cumsum([1, row_counts(1:end - 1)]), ...
                     'selectors', selectors, 'noise', noise, 'angle_rows', angle_rows);
end

function covariance = requireCovariance(meas_covs, field, dimension)
    % Fetch a finite, real, symmetric positive-definite covariance.
    % An empty meas_covs means noise was not requested, so a placeholder is returned.
    if isempty(meas_covs)
        covariance = zeros(dimension);
        return
    end

    if ~isfield(meas_covs, field)
        error('coa:meas:models:MissingCovariance', ...
              'meas_covs.%s is required by the selected groups.', field);
    end
    covariance = meas_covs.(field);

    % chol succeeds (flag 0) only for a positive-definite matrix.
    valid = isequal(size(covariance), [dimension, dimension]) && ...
            isfloat(covariance) && isreal(covariance) && ...
            all(isfinite(covariance), 'all');
    if valid
        if issymmetric(covariance)
            [~, chol_flag] = chol(covariance);
            valid = chol_flag == 0;
        else
            valid = false;
        end
    end

    if ~valid
        error('coa:meas:models:InvalidCovariance', ...
              ['meas_covs.%s must be a finite, real, symmetric positive ' ...
               'definite %dx%d matrix.'], ...
              field, dimension, dimension);
    end
end
