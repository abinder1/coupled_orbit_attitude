% Copyright (c) 2026 Andrew Binder

function metrics = dopMetrics(lines_of_sight, clock_columns)
    % DOPMETRICS Snapshot dilution of precision in user-local axes.
    %   metrics = lunarPntDopSupport.dopMetrics(lines_of_sight, clock_columns)
    %   builds the pseudorange geometry matrix G = [-l_k', c_k] for unit
    %   lines of sight l_k (user to satellite) and clock partials c_k, and
    %   returns the square roots of the diagonal of (G' G)^-1.
    %
    %   lines_of_sight  N-by-3 unit vectors in the local axes (e_r, e_t1, e_t2),
    %                   e_r along the Moon-to-user line [-]
    %   clock_columns   N-by-C clock partials: C = 0 (no clock state),
    %                   C = 1 (one receiver clock, a column of ones) or C = 2
    %                   (receiver clock plus an inter-system time offset)
    %   metrics         struct: n (satellites used), radial, cross_1, cross_2,
    %                   cross (root-sum-square of the two cross-track DOPs),
    %                   pdop, tdop (C-by-1, empty for C = 0), gdop; all NaN
    %                   when the geometry is singular or N < 3 + C.
    %
    %   Unit-variance, equal-weight DOP (Misra & Enge, Global Positioning
    %   System, Ch. 6). The split into Moon-line and cross-track axes is this
    %   experiment's own.
    arguments
        lines_of_sight (:, 3) double
        clock_columns double = zeros(size(lines_of_sight, 1), 0)
    end

    n = size(lines_of_sight, 1);
    n_clock = size(clock_columns, 2);
    metrics = struct('n', n, 'radial', NaN, 'cross_1', NaN, 'cross_2', NaN, ...
                     'cross', NaN, 'pdop', NaN, 'tdop', NaN(n_clock, 1), ...
                     'gdop', NaN);
    if n < 3 + n_clock
        return
    end

    geometry = [-lines_of_sight, clock_columns];
    normal = geometry' * geometry;
    % Treat a numerically singular geometry (e.g. one system with no
    % satellites, or all lines of sight parallel) as unavailable.
    if rcond(normal) < 1e-15
        return
    end
    variances = diag(inv(normal));

    metrics.radial = sqrt(variances(1));
    metrics.cross_1 = sqrt(variances(2));
    metrics.cross_2 = sqrt(variances(3));
    metrics.cross = sqrt(variances(2) + variances(3));
    metrics.pdop = sqrt(sum(variances(1:3)));
    metrics.tdop = sqrt(variances(4:end));
    metrics.gdop = sqrt(sum(variances));
end
