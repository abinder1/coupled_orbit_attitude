% Copyright (c) 2026 Andrew Binder

function settings = style()
    % STYLE Page width, font size and colors shared by the GNSS figures.
    %   settings = gnssL1Support.figures.style() returns:
    %     width_cm    text width of an AIAA journal page, 6.5 in [cm]
    %     half_width_cm    width of one of two panels side by side [cm]
    %     panel_height_cm  height of one panel of a multi-part figure [cm]
    %     font_size   every font in the figures [pt]
    %     font_name   every font's typeface: AIAA figures use 12 pt Times New
    %                 Roman wherever it fits
    %     colors      Okabe-Ito colorblind-safe RGB rows in [0, 1]: blue,
    %                 vermilion, bluish green, reddish purple, orange,
    %                 sky blue (Okabe and Ito 2008, "Color Universal Design")
    %     constellation_names  struct of each constellation's printed name,
    %                 keyed gps, glonass, galileo, beidou
    %     constellation_colors  struct of each constellation's RGB row, the
    %                 same keys: one color per constellation in every figure
    %     light_grey  RGB of background shading (samples with no fix)
    %     dark_grey   RGB of reference lines
    OKABE_ITO = [0 114 178; 213 94 0; 0 158 115; 204 121 167; 230 159 0; ...
                 86 180 233];
    RGB_LEVELS = 255;
    settings = struct('width_cm', 16.5, 'half_width_cm', 8.1, 'panel_height_cm', 6, ...
                      'font_size', 12, 'font_name', 'Times New Roman', ...
                      'colors', OKABE_ITO / RGB_LEVELS, ...
                      'light_grey', [0.9 0.9 0.9], 'dark_grey', [0.4 0.4 0.4]);
    settings.constellation_names = struct('gps', "GPS", 'glonass', "GLONASS", ...
                                          'galileo', "Galileo", 'beidou', "BeiDou");
    settings.constellation_colors = struct('gps', settings.colors(1, :), ...
                                           'glonass', settings.colors(2, :), ...
                                           'galileo', settings.colors(3, :), ...
                                           'beidou', settings.colors(4, :));
end
