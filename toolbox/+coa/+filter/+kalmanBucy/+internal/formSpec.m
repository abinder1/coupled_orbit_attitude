% Copyright (c) 2026 Andrew Binder

function spec = formSpec(form, n, record, dynamics, measurement_model, ...
                         measurement_jacobian, noise_density)
    % FORMSPEC What one covariance form needs to be integrated and read back.
    %   spec = coa.filter.kalmanBucy.internal.formSpec(form, n, record, ...
    %       dynamics, measurement_model, measurement_jacobian, noise_density)
    % Handles for one form: rhs (the right-hand side), pack (x-hat, P, z~ to
    % the packed vector), covariance_of (packed vector to P), tolerance
    % (default AbsTol for a piece starting at a packed vector), and repack
    % (applied at each solver restart). Inputs:
    %   form                  "covariance", "information", "square_root" or
    %                         "hamiltonian".
    %   n                     State length.
    %   record                [z~, z~_dot] = record(t), the measurement record.
    %   dynamics, measurement_model
    %                         Handles as coa.filter.kalmanBucy.rate takes them.
    %   measurement_jacobian  m-by-n H, constant over the run.
    %   noise_density         m-by-m R, a power spectral density.
    %| pragma Justify(metric, "parameters", "filter inputs");
    weighted_jacobian = (noise_density \ measurement_jacobian)';
    robust = @(x, P, z) x - (noise_density \ (measurement_jacobian * P))' * z;
    spec.repack = @(y) y;
    switch form
        case "covariance"
            spec.rhs = @(t, y) coa.filter.kalmanBucy.robustRhs(t, y, record, ...
                                                               dynamics, ...
                                                               measurement_model);
            spec.pack = @(x, P, z) [robust(x, P, z); P(:)];
            spec.covariance_of = @(y) symmetric(y(n + 1:end), n);
            spec.tolerance = @(y) [1e-12 * ones(n, 1); 1e-26 * ones(n^2, 1)];
        case "information"
            spec.rhs = @(t, y) coa.filter.kalmanBucy.informationRhs(t, y, record, ...
                                                                    dynamics, ...
                                                                    measurement_model);
            spec.pack = @(x, P, z) packInformation(x, P, z, weighted_jacobian);
            spec.covariance_of = @(y) inv(symmetric(y(n + 1:end), n));
            spec.tolerance = @(y) informationTolerance(y, n);
        case "square_root"
            spec.rhs = @(t, y) coa.filter.kalmanBucy.squareRootRhs(t, y, record, ...
                                                                   dynamics, ...
                                                                   measurement_model);
            spec.pack = @(x, P, z) [robust(x, P, z); lowerFactor(P)];
            spec.covariance_of = @(y) squareOf(y(n + 1:end), n);
            spec.tolerance = @(y) squareRootTolerance(y, n);
        case "hamiltonian"
            spec.rhs = @(t, y) coa.filter.kalmanBucy.hamiltonianRhs(t, y, record, ...
                                                                    dynamics, ...
                                                                    measurement_model);
            spec.pack = @(x, P, z) [robust(x, P, z); reshape(eye(n), [], 1); P(:)];
            spec.covariance_of = @(y) ratioOf(y, n);
            spec.tolerance = @(y) hamiltonianTolerance(y, n);
            % Restart with X = I and Y = P; xi does not change.
            spec.repack = @(y) [y(1:n); reshape(eye(n), [], 1); ...
                                reshape(ratioOf(y, n), [], 1)];
    end
end

function packed = packInformation(state, covariance, offset_record, ...
                                  weighted_jacobian)
    % [eta; I(:)] with eta = I x-hat - H' R^-1 z~ (eq:kb-information-robust).
    information = inv(covariance);
    information = (information + information') / 2;
    packed = [information * state - weighted_jacobian * offset_record
              information(:)];
end

function covariance = squareOf(factor, n)
    % P = S S' from the stored factor.
    factor = reshape(factor, n, n);
    covariance = factor * factor';
end

function covariance = ratioOf(packed, n)
    % Symmetrized P = Y X^-1 from [xi; X(:); Y(:)].
    denominator = reshape(packed(n + 1:n + n^2), n, n);
    numerator = reshape(packed(n + n^2 + 1:end), n, n);
    covariance = numerator / denominator;
    covariance = (covariance + covariance') / 2;
end

function tolerance = informationTolerance(packed, n)
    % Information form: I_ij scaled by sqrt(I_ii I_jj) and eta_i by I_ii at
    % the start of the piece, since I spans many orders of magnitude.
    scale = sqrt(abs(diag(symmetric(packed(n + 1:end), n))));
    tolerance = [1e-12 * scale.^2; 1e-12 * reshape(scale * scale', [], 1)];
end

function tolerance = squareRootTolerance(packed, n)
    % Row i of S has norm sqrt(P_ii), so S_ij is scaled by sqrt(P_ii) at the
    % start of the piece; a fixed AbsTol would loosen as the transient
    % shrinks S by orders of magnitude.
    scale = sqrt(abs(diag(squareOf(packed(n + 1:end), n))));
    tolerance = [1e-12 * ones(n, 1); 1e-12 * repmat(scale, n, 1)];
end

function tolerance = hamiltonianTolerance(packed, n)
    % X starts near I; Y_ij scaled by sqrt(P_ii P_jj) at the start of the piece.
    scale = sqrt(abs(diag(ratioOf(packed, n))));
    tolerance = [1e-12 * ones(n, 1); 1e-12 * ones(n^2, 1)
                 1e-12 * reshape(scale * scale', [], 1)];
end

function matrix = symmetric(entries, n)
    % Symmetrized n-by-n matrix from its n^2 stored entries.
    matrix = reshape(entries, n, n);
    matrix = (matrix + matrix') / 2;
end

function entries = lowerFactor(covariance)
    % Stored lower Cholesky factor S of P = S S'.
    entries = reshape(chol((covariance + covariance') / 2, 'lower'), [], 1);
end
