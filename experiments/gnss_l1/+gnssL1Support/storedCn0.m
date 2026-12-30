% Copyright (c) 2026 Andrew Binder

function stored = storedCn0(cn0_dbhz)
    % STOREDCN0 C/N0 as int16 hundredths of a dB-Hz, for saving.
    %   stored = gnssL1Support.storedCn0(cn0_dbhz) halves the size of
    %   single precision; the rounding, at most 0.005 dB-Hz, is far below
    %   the transmit patterns' several-dB uncertainty. NaN (a line
    %   Earth-blocked or outside the body cut) becomes intmin('int16').
    %   Read back with
    %     cn0_dbhz = double(stored) / 100;
    %     cn0_dbhz(stored == intmin('int16')) = NaN;
    %
    %   Args:
    %     cn0_dbhz: C/N0, any shape, NaN where there is none [dB-Hz].
    %
    %   Returns:
    %     stored: int16, the same shape [0.01 dB-Hz].
    arguments
        cn0_dbhz double
    end
    CENTI_PER_UNIT = 100;
    stored = int16(round(CENTI_PER_UNIT * cn0_dbhz));
    stored(isnan(cn0_dbhz)) = intmin('int16');
end
