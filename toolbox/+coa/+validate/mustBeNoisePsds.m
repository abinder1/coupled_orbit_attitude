% Copyright (c) 2026 Andrew Binder

function mustBeNoisePsds(process_noise)
    % MUSTBENOISEPSDS Validate the filter's process-noise PSDs.
    %   coa.validate.mustBeNoisePsds(process_noise) errors unless each of the
    %   four fields coa.filter.processNoise documents is a finite,
    %   nonnegative scalar.
    fields = ["tension_psd", "transverse_psd", "body_3_acceleration_psd", ...
              "common_acceleration_psd"];
    for field = fields
        validateattributes(process_noise.(field), {'double'}, ...
                           {'scalar', 'real', 'finite', 'nonnegative'}, ...
                           'processNoise', char(field));
    end
end
