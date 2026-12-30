% Copyright (c) 2026 Andrew Binder

function drawBand(target, band, color, name)
    % DRAWBAND A light band between two daily quantiles and a line for a third.
    %   gnssL1Support.figures.year.drawBand(target, band, color, name) shades
    %   from the first row of band to the third and draws the second as a
    %   line, which alone appears in the legend.
    %
    %   Args:
    %     target: the axes to draw in.
    %     band: 3-by-days quantiles (dailyQuantiles), low, middle, high.
    %     color: RGB in [0, 1].
    %     name: legend text of the middle line.
    arguments
        target (1, 1) matlab.graphics.axis.Axes
        band (3, :) double
        color (1, 3) double {mustBeInRange(color, 0, 1)}
        name (1, 1) string
    end

    BAND_ALPHA = 0.25;
    day_numbers = 1:size(band, 2);
    hold(target, 'on');

    % Days with no value (all NaN) leave a gap in the band, not a spike.
    known = ~isnan(band(1, :));
    fill(target, [day_numbers(known), fliplr(day_numbers(known))], ...
         [band(1, known), fliplr(band(3, known))], color, 'FaceAlpha', BAND_ALPHA, ...
         'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(target, day_numbers, band(2, :), '-', 'Color', color, 'LineWidth', 1, ...
         'DisplayName', name);
end
