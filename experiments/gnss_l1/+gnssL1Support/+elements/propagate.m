% Copyright (c) 2026 Andrew Binder

function positions_km = propagate(elements, epochs_et)
    % PROPAGATE Earth-centered J2000 positions of GNSS satellites by SGP4.
    %   positions_km = gnssL1Support.elements.propagate(elements, epochs_et)
    %   propagates each satellite in elements (gnssL1Support.elements.read) to
    %   every epoch with Mice's SGP4 (cspice_evsgp4, the Vallado et al. 2006
    %   revision), then rotates SGP4's TEME-of-date output to J2000 with
    %   cspice_pxform('COA_TEME', 'J2000', et) (data/gnss_l1/teme.tf).
    %
    %   epochs_et is a vector of TDB seconds past J2000. positions_km is
    %   3-by-numel(epochs_et)-by-n, Earth-centered J2000 positions [km], in
    %   the order of the satellites in elements. Needs gnssL1Support.elements.loadSpice
    %   first.
    arguments
        elements (1, 1) struct
        epochs_et (1, :) double {mustBeFinite}
    end

    % WGS-72 constants, the set SGP4 element sets are fitted with: J2, J3, J4,
    % KE [Earth radii^1.5/min], QO and SO [km], Earth radius [km], distance
    % units per Earth radius. Values from the cspice_evsgp4 documentation.
    WGS72_GEOPHYSICAL = [1.082616e-3; -2.53881e-6; -1.65597e-6; ...
                         7.43669161e-2; 120; 78; 6378.135; 1];

    satellite_count = size(elements.sgp4, 2);
    positions_km = zeros(3, numel(epochs_et), satellite_count);
    for t = 1:numel(epochs_et)
        % One TEME-to-J2000 rotation per epoch serves every satellite.
        teme_to_j2000 = cspice_pxform('COA_TEME', 'J2000', epochs_et(t));
        for s = 1:satellite_count
            state = cspice_evsgp4(epochs_et(t), WGS72_GEOPHYSICAL, ...
                                  elements.sgp4(:, s));
            positions_km(:, t, s) = teme_to_j2000 * state(1:3);
        end
    end
end
