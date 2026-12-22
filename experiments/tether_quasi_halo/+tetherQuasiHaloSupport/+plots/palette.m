% Copyright (c) 2026 Andrew Binder

function colors = palette()
    % PALETTE Figure colors shared by the quasi-halo plots.
    %   colors = tetherQuasiHaloSupport.plots.palette() returns RGB rows: series
    %   (categorical slots 1-3: blue, orange, aqua, used in this fixed
    %   order), ink and secondary text, a muted context gray, and a
    %   256-by-3 one-hue blue sequential colormap (light to dark) for time.
    %   These are the colorblind-validated default palette's first three
    %   slots and blue ramp, steps 250-700.
    % Each 6-digit hex code becomes one RGB row in [0, 1].

    hex = @(codes) reshape(sscanf(strjoin(codes, ''), '%2x'), 3, []).' / 255;

    colors.series = hex(["257de0", "f47230", "00b894"]);
    colors.ink = hex("191919");
    colors.secondary = hex("666666");
    colors.context = hex("b4b4b4");

    % Blue ramp steps 250-700, interpolated to 256 colors, light to dark.
    ramp = hex(["84b9f3", "6aabf1", "519ced", "338ced", "257de0", ...
                "2370cd", "1b64be", "1757ac", "0f4a96", "0e3d7e"]);
    colors.sequential = interp1(linspace(0, 1, size(ramp, 1)), ramp, ...
                                linspace(0, 1, 256));
end
