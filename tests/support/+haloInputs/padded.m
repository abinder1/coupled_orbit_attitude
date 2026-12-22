% Copyright (c) 2026 Andrew Binder

function [parameters, options, patches, retained_index] = padded(tc)
    % PADDED Circular ephemeris, options and a padded equilibrium reference.
    % Unit scales, two patches per revolution, retained from tau = 0.3, and a
    % temporary run folder that the test case tc removes.
    [parameters, mu] = testInputs.circularEphemerisInputs();
    scales = struct('length', 1, 'time', 1, 'origin_et', 0);
    parameters.force.scales = scales;
    parameters.ephemeris.scales = scales;
    options = ephemerisHaloSupport.homotopyOptions();
    options.length_scale = 1;
    options.time_scale = 1;
    options.per_revolution = 2;
    options.samples_per_segment = 8;
    options.output_folder = tempname;
    mkdir(options.output_folder);
    tc.addTeardown(@rmdir, options.output_folder, 's');
    [patches, retained_index] = ...
        ephemerisHaloSupport.paddedReference(haloInputs.equilibrium(mu), 0.08, ...
                                             0.3, parameters, options);
end
