% Copyright (c) 2026 Andrew Binder

function types = transmitterTypes(elements)
    % TRANSMITTERTYPES Transmit pattern type of each satellite in a snapshot.
    %   types = gnssL1Support.patterns.transmitterTypes(elements) names, for each
    %   satellite of elements (gnssL1Support.elements.read), the field of
    %   gnssL1Support.patterns.forTypes that describes its transmitter: the
    %   GPS block from the CelesTrak name line ("GPS BIIF-3 (PRN 24)" gives
    %   "gps_iif"), else the constellation ("glonass", "galileo", "beidou").
    %   types is an N-by-1 string. Errors gnssL1:patterns:transmitterTypes:UnknownBlock
    %   for a GPS name with no known block.
    arguments
        elements (1, 1) struct
    end

    types = elements.constellation;
    is_gps = types == "gps";

    % The block follows "GPS B" in the name; IIRM before IIR, IIF and III.
    % A cell array in gives one cell per name out, even for a single name.
    blocks = regexp(cellstr(elements.name(is_gps)), '^GPS B(IIRM|IIR|IIF|III)\>', ...
                    'tokens', 'once');
    unknown = cellfun(@isempty, blocks);
    if any(unknown)
        names = elements.name(is_gps);
        error('gnssL1:patterns:transmitterTypes:UnknownBlock', ...
              'No GPS block in: %s.', strjoin(names(unknown), ', '));
    end
    types(is_gps) = "gps_" + lower(string(blocks));
end
