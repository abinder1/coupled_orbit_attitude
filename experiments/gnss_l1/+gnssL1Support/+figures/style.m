% Copyright (c) 2026 Andrew Binder

function settings = style()
    % STYLE Page width, font size and colors shared by the GNSS figures.
    %   settings = gnssL1Support.figures.style() returns:
    %     width_cm    width of a two-column journal page [cm]
    %     font_size   every font in the figures [pt]
    %     colors      Okabe-Ito colorblind-safe RGB rows in [0, 1]: blue,
    %                 vermilion, bluish green, reddish purple, orange,
    %                 sky blue (Okabe and Ito 2008, "Color Universal Design")
    %     light_grey  RGB of background shading (samples with no fix)
    %     dark_grey   RGB of reference lines
    OKABE_ITO = [0 114 178; 213 94 0; 0 158 115; 204 121 167; 230 159 0; ...
                 86 180 233];
    RGB_LEVELS = 255;
    settings = struct('width_cm', 17, 'font_size', 9, ...
                      'colors', OKABE_ITO / RGB_LEVELS, ...
                      'light_grey', [0.9 0.9 0.9], 'dark_grey', [0.4 0.4 0.4]);
end
