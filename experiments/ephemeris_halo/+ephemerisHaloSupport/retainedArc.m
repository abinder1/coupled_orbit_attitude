% Copyright (c) 2026 Andrew Binder

function [first, last] = retainedArc(options)
    % RETAINEDARC Patch indices that bound the retained arc of a padded reference.
    %   [first, last] = ephemerisHaloSupport.retainedArc(options) returns the
    %   first and last patch of the retained revolutions, from the
    %   padding_before, retained_revolutions and per_revolution fields of the
    %   experiment options. The padded reference anchors patch first at perigee.
    first = options.padding_before * options.per_revolution + 1;
    last = first + options.retained_revolutions * options.per_revolution;
end
