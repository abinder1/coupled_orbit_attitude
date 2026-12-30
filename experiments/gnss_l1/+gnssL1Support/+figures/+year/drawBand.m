% Copyright (c) 2026 Andrew Binder

function drawBand(target, band, color, name, options)
    % DRAWBAND A light band between two daily quantiles and a line for a third.
    %   gnssL1Support.figures.year.drawBand(target, band, color, name) shades
    %   from the first row of band to the third and draws the second as a
    %   line, which alone appears in the legend. Every median line is kept
    %   above every band, so a later band never hides an earlier line.
    %
    %   Args:
    %     target: the axes to draw in.
    %     band: 3-by-days quantiles (dailyQuantiles), low, middle, high.
    %     color: RGB in [0, 1].
    %     name: legend text of the middle line.
    %     options.LineStyle: of the middle line, '-' unless given; a dashed
    %       line tells apart two medians that nearly coincide.
    arguments
        target (1, 1) matlab.graphics.axis.Axes
        band (3, :) double
        color (1, 3) double {mustBeInRange(color, 0, 1)}
        name (1, 1) string
        options.LineStyle (1, 1) string = "-"
    end

    BAND_ALPHA = 0.25;
    day_numbers = 1:size(band, 2);
    hold(target, 'on');

    % Days with no value (all NaN) leave a gap in the band, not a spike.
    known = ~isnan(band(1, :));
    fill(target, [day_numbers(known), fliplr(day_numbers(known))], ...
         [band(1, known), fliplr(band(3, known))], color, 'FaceAlpha', BAND_ALPHA, ...
         'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(target, day_numbers, band(2, :), 'LineStyle', options.LineStyle, ...
         'Color', color, 'LineWidth', 1, 'DisplayName', name);
    uistack(findobj(target, 'Type', 'line'), 'top');
end
