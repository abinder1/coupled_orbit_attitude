% Copyright (c) 2026 Andrew Binder

function options = demoOptions()
    % DEMOOPTIONS Monte Carlo, analysis, and plotting settings for the demo.
    %   options = tetherFilterDemoSupport.demoOptions()
    % The scenario itself is coa.sim.ScenarioConfig.

    % Seed of the one random stream behind every sampled estimate and all
    % measurement noise.
    options.random_seed = 1;

    % Monte Carlo size and the ANEES confidence level.
    options.monte_carlo_runs = 100;
    options.nees_confidence = 0.95;

    % Post-fit sigmas are floored at this fraction of the sensor sigma.
    options.residual_sigma_floor = 0.1;
    options.corner_ellipse_sigma = 3;
    options.plot_samples_per_interval = 31;

    % Each plot is "off", "show" (on screen), "save" (to file, hidden) or
    % "both" (on screen and to file); see coa.figures.checkModes.
    options.plot_modes = struct('prediction_history', "show", ...
                                'trajectory', "show", ...
                                'anees', "show", ...
                                'rmse', "show", ...
                                'innovations', "show", ...
                                'residuals', "show", ...
                                'corner', "off", ...
                                'relative_corner', "show");

    % Saved plots go to runs/tetherFilterDemo at the repository root.
    experiment_folder = fileparts(fileparts(mfilename('fullpath')));
    options.plot_output_folder = fullfile(experiment_folder, '..', '..', 'runs', ...
                                          'tetherFilterDemo');
    options.plot_file_format = "png";
    options.plot_resolution = 150;
    options.body_names = ["Counterweight (1)", ...
                          "Catch mechanism (2)", "Payload (3)"];
end
