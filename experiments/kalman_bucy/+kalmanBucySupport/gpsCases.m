% Copyright (c) 2026 Andrew Binder

function cases = gpsCases()
    % GPSCASES Position-fix noise cases for an Earth-Moon L1 user.
    %   cases = kalmanBucySupport.gpsCases() returns a 1x4 struct array with
    %     name     Short identifier, used in file names.
    %     label    Text for logs, figures and the report.
    %     sigma_m  1x3 position-fix 1-sigma on rotating [x, y, z] [m].
    %   The values are the ends of the snapshot 1-sigma ranges in Table 7 of
    %   Binder, "Geometry-Limited Positioning at the Earth-Moon L1 Point from
    %   Lunar PNT Sidelobes and Earth GPS Sidelobes" (technical report, draft
    %   of 2026-12-11; experiments/lunar_pnt_dop on branch lunar-pnt-dop):
    %     GPS only               3-7 km along the Earth-Moon line,
    %                            90-170 m across;
    %     GPS + lunar, one clock 3-35 m along, 50-650 m across.
    %   From L1 the Earth-Moon line stays close to the rotating x axis, so
    %   "along" is put on x and "across" on y and z, a constant anisotropic R
    %   (a modeling choice of this work; the exact R rotates with the line
    %   of sight). Pairing the low ends and the high ends brackets each range.
    names = ["gps_best", "gps_worst", "combined_best", "combined_worst"];
    labels = ["GPS only, best", "GPS only, worst", ...
              "GPS + lunar, best", "GPS + lunar, worst"];
    along_m = [3000, 7000, 3, 35];
    across_m = [90, 170, 50, 650];
    cases = struct('name', cellstr(names), 'label', cellstr(labels), ...
                   'sigma_m', num2cell([along_m; across_m; across_m], 1));
    for k = 1:numel(cases)
        cases(k).name = string(cases(k).name);
        cases(k).label = string(cases(k).label);
        cases(k).sigma_m = cases(k).sigma_m';
    end
end
