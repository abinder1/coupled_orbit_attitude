% Copyright (c) 2026 Andrew Binder

% tetherSpringDamperAccelDemo
%   States-only comparison of a critically damped spring-damper tether
%   (coa.tether.springDamperAccel, zeta = 1, c = 2 * sqrt(k)) against the
%   same tether with no spring or damper (k = c = 0).
%
%   Both tethers start with the same broken constraint: extra length and
%   length rate relative to the prescribed history L(t) = L_0 + Ldot * t. They
%   are integrated for one day in the CR3BP for every Ldot in
%   [-0.5, 0.5] m/s. With k = c = 0 only the feedforward terms act (free
%   accelerations and centripetal), so the length error never decays:
%   e(t) = e_0 + e_dot_0 * t. With the critically damped gains the error obeys
%   e_ddot + 2 * omega_n * e_dot + omega_n^2 * e = 0, whose exact solution is
%   e(t) = (e_0 + (e_dot_0 + omega_n * e_0) * t) * exp(-omega_n * t).
%
%   Figures compare the two tethers through
%     - length and length-rate error against the exact theory,
%     - tension and the spring, damper, and feedforward contributions,
%     - how far apart the two trajectories, spin rates, and orientations drift,
%     - the separation vector in the plane, and
%     - solver cost (ode113 steps, function evaluations, wall time).
%   Settings are in +tetherDynamicsSupport/demoConfig.m; set its plot_modes
%   to "off" for the printed table only, or "save" to write the figures to
%   runs/tether_dynamics/<timestamp>. The integration, report and plots are in
%   the same package (+reports, +plots).

%% Run the comparison

clear;
clc;
close('all');
experiment_folder = fileparts(mfilename('fullpath'));
addpath(experiment_folder, fullfile(experiment_folder, '..', '..', 'toolbox'));
import tetherDynamicsSupport.*
import tetherDynamicsSupport.plots.*
import tetherDynamicsSupport.reports.*

config = demoConfig();
coa.figures.checkModes(config.plot_modes, fieldnames(config.plot_modes));
problem = makeProblem(config);
runs = runCases(config, problem);
printComparison(config, problem, runs);
plotErrorHistories(config, problem, runs);
plotForces(config, runs);
plotTrajectoryDifference(config, runs);
plotGeometry(config, runs);
plotCost(config, runs);
