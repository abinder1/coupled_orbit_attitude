% Copyright (c) 2026 Andrew Binder

function truth = withNoise(truth, noise_density, measurement_jacobian)
    % WITHNOISE Measurement record of a truth realization for a given noise PSD.
    %   truth = kalmanBucySupport.withNoise(truth, noise_density, ...
    %       measurement_jacobian)
    %   scales truth.unit_noise (a standard Brownian path, 9xN) to intensity
    %   noise_density (9x9 PSD R, nondimensional) and sets
    %     offset_record 9xN z~ = truth.signal + chol(R)' * unit_noise.
    %     record        Handle [z~, c] = record(t) for
    %                   coa.filter.kalmanBucy.runFilter, z~ linear between grid
    %                   points and c = H x_ref(t).
    %   Reusing one truth with several R gives the noise cases the same
    %   process-noise and measurement-noise draws (common random numbers).
    arguments
        truth (1, 1) struct
        noise_density (9, 9) double
        measurement_jacobian (9, 18) double
    end

    truth.offset_record = truth.signal + chol(noise_density, 'lower') * ...
                          truth.unit_noise;
    interpolant = griddedInterpolant(truth.grid, truth.offset_record', 'linear');
    reference = truth.reference;
    truth.record = @(t) recordAt(t, interpolant, reference, measurement_jacobian);
end

function [offset_record, reference_rate] = recordAt(time, interpolant, reference, ...
                                                    measurement_jacobian)
    % Interpolated z~ and the reference prediction c = H x_ref at time.
    offset_record = interpolant(time)';
    reference_rate = measurement_jacobian * deval(reference, time, 1:18);
end
