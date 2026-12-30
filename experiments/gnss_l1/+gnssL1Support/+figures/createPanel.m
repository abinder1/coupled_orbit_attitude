% Copyright (c) 2026 Andrew Binder

function panel = createPanel(size_cm)
    % CREATEPANEL Axes alone in a new figure of one panel's print size.
    %   panel = gnssL1Support.figures.createPanel(size_cm) opens a figure
    %   (gnssL1Support.figures.create) holding one axes. Each part of a
    %   multi-part figure is drawn this way and saved on its own
    %   (writePanels), so the paper can label it a), b), ... as AIAA asks.
    %
    %   Args:
    %     size_cm: [width, height] of the panel as printed [cm].
    %
    %   Returns:
    %     panel: the new axes.
    arguments
        size_cm (1, 2) double {mustBePositive}
    end

    style = gnssL1Support.figures.style();
    figure_handle = gnssL1Support.figures.create(size_cm(1), size_cm(2), ...
                                                 style.font_size);
    panel = axes(figure_handle);
end
