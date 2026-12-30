% Copyright (c) 2026 Andrew Binder

function mean_db = meanPowerDb(values_db, dim)
    % MEANPOWERDB Mean of decibel values taken as linear power.
    %   mean_db = gnssL1Support.patterns.meanPowerDb(values_db, dim) is
    %   10 log10(mean(10^(values_db / 10))) along dimension dim: the power a
    %   receiver sees on average, not the mean of the decibels. values_db is
    %   in dB, dBi or dBW; mean_db is in the same unit, with size 1 along dim.
    arguments
        values_db double
        dim (1, 1) double {mustBeInteger, mustBePositive}
    end

    mean_db = 10 * log10(mean(10.^(values_db / 10), dim));
end
