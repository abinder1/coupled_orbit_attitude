% Copyright (c) 2026 Andrew Binder

% tetherHaloDemo
%   Demonstrates coa.tether.springDamperAccel by propagating a spinning
%   two-mass tether that is carried along a CR3BP halo orbit, with its length
%   prescribed as L(t) = L0 + Ldot * t. Three cases are compared: reeling in
%   (Ldot = -0.5 m/s), a fixed-length tether (Ldot = 0), and reeling out
%   (Ldot = +0.5 m/s).
%
%   Each mass moves under the unconstrained CR3BP acceleration plus a tether
%   force along the line of sight: a critically damped spring-damper on the
%   length error. The tether model takes a handle to the single-particle CR3BP
%   physics and returns the stacked accelerations directly.
%
%   Figures:
%     1. Tether length versus time, with the constraint residual.
%     2. Tether geometry relative to its center of mass, colored by time.
%     3. Context: the tether's center of mass along the halo orbit.
%     4. Endpoint paths of the fixed-length tether over the first day, with a
%        zoom on the first two hours.
%   Set save_figures below to export them as PDFs under figures/. The plot
%   functions are in +tetherDynamicsSupport/+halo.
%
%   State convention (nondimensional, CR3BP rotating frame):
%     sv = [p_cw; p_cm; v_cw; v_cm], with CW = counterweight, CM = catch mechanism.

%% Script setup

clear;
clc;
close('all');
experiment_folder = fileparts(mfilename('fullpath'));
addpath(experiment_folder, fullfile(experiment_folder, '..', '..', 'toolbox'));
import tetherDynamicsSupport.halo.*

save_figures = false;  % Set true to export each figure as a vector PDF

ode_opts = odeset('AbsTol', 1e-10, 'RelTol', 1e-10);

%% System parameters

% The Earth-Moon scales, tether and halo of the filter scenario
% (coa.sim.ScenarioConfig), with JPL's Earth-Moon mass ratio.
config = coa.sim.ScenarioConfig();
L_star = config.length_scale;       % Length unit [km]
T_star = config.time_scale;         % Time unit [s]
mu = coa.orbit.earthMoonMassRatio();  % Moon's mass fraction

% Tether parameterization
L = config.tether_length_km;        % Initial tether length [km]
spin_rate = config.spin_rate;       % Inertial spin rate about +z [rad/s]
eta = config.mass_2_fraction;       % Catch mechanism's share, m_cm / (m_cw + m_cm)
lhat_0 = config.tether_direction;   % Initial unit vector from the CM toward the CW

% Halo orbit that the tether's center of mass starts on (rotating frame)
halo_IC = config.halo_state;
halo_PD = config.halo_period;       % Halo period (nondimensional)

% Propagation span and the reel-rate cases to compare. Over two days, +-0.5 m/s
% changes the length by +-86 km. That keeps the tether (L, ScenarioConfig's
% tether_length_km) away from zero length, where the separation constraint is
% singular, as long as L is well above 86 km.
prop_days = 2;
rates_ms = [-0.5, 0, 0.5];  % Prescribed Ldot [m/s]
n_samples = 3000;

%% Case definitions

% Colorblind-safe palette (Okabe-Ito)
colors = [0.835, 0.369, 0.000; ...  % vermilion: reeling in
          0.000, 0.447, 0.698; ...  % blue: fixed length
          0.000, 0.619, 0.451];     % green: reeling out
labels = ["Reel in, $\dot{L} = -0.5$ m/s", ...
          "Fixed length, $\dot{L} = 0$", ...
          "Reel out, $\dot{L} = +0.5$ m/s"];

% The physics of a single unconstrained particle. The tether model calls this
% once per mass, so any other force model with the same signature (including
% Jacobians when requested) can be swapped in.
accel_fn = @(~, x) coa.orbit.cr3bp(x, mu);

% Critically damped spring-damper tether (k = wn^2, c = 2 * wn, wn = spin
% rate) driving the length toward L(t) = L0 + Ldot * t from t = 0.
spring_damper = config.spring_damper;

day_s = coa.util.secondsPerDay();
t_eval = linspace(0, prop_days * day_s / T_star, n_samples);

cases = struct('rate_ms', num2cell(rates_ms));
m_per_km = coa.util.metersPerKilometer();

%% Propagate each case

for k = 1:numel(cases)
    % m/s -> km/s, then divide by the speed unit L_star / T_star.
    length_dot = cases(k).rate_ms / m_per_km * T_star / L_star;  % nondimensional

    sv_0 = coa.tether.initialState(halo_IC, L / L_star, eta, ...
                                   spin_rate * T_star, length_dot, lhat_0);

    ode_func = @(t, sv) tetherDynamics(t, sv, eta, length_dot, accel_fn, ...
                                       spring_damper);
    sol = ode113(ode_func, [t_eval(1), t_eval(end)], sv_0, ode_opts);
    sv = deval(sol, t_eval);

    % Dimensional positions [km], one column per sample time; the center of
    % mass weights the CM by eta.
    [cw, cm] = deal(zeros(3, numel(t_eval)));
    for j = 1:numel(t_eval)
        positions = coa.util.splitState(sv(:, j)) * L_star;
        cw(:, j) = positions(:, 1);
        cm(:, j) = positions(:, 2);
    end

    cases(k).label = labels(k);
    cases(k).color = colors(k, :);
    cases(k).t_days = t_eval * T_star / day_s;
    cases(k).cw = cw;
    cases(k).cm = cm;
    cases(k).com = (1 - eta) * cw + eta * cm;
    cases(k).length = vecnorm(cm - cw);

    % The constraint should hold: |p_cm - p_cw| = L0 + Ldot * t
    prescribed = L + cases(k).rate_ms / m_per_km * t_eval * T_star;
    cases(k).prescribed = prescribed;
    cases(k).residual_m = abs(cases(k).length - prescribed) * m_per_km;
end

%% Reference halo orbit for context (single particle, no tether)

halo_func = @(~, x) [x(4:6); coa.orbit.cr3bp(x, mu)];
halo_sol = ode113(halo_func, [0, halo_PD], halo_IC, ode_opts);
halo_xyz = deval(halo_sol, linspace(0, halo_PD, 600)) * L_star;
halo_xyz = halo_xyz(1:3, :);

%% Figures

% Figure 4 shows only the fixed-length case.
figs = [plotLengthHistory(cases, ode_opts), ...
        plotTetherGeometry(cases, eta, prop_days), ...
        plotHaloContext(cases, halo_xyz, mu, L_star), ...
        plotEndpointMotion(cases(rates_ms == 0), 1)];

if save_figures
    out_dir = fullfile(experiment_folder, 'figures');
    exportFigures(figs, out_dir, ["tetherLength", "tetherGeometry", ...
                                  "tetherHalo", "tetherEndpoints"]);
end

%% Local functions
function sv_dot = tetherDynamics(t, sv, eta, length_dot, accel_fn, spring_damper)
    % Time derivative of sv = [p_cw; p_cm; v_cw; v_cm]. The tether model returns
    % the stacked accelerations [a_cw; a_cm] of the critically damped
    % spring-damper.

    % Per-mass [position; velocity] from the stacked state.
    [positions, velocities] = coa.util.splitState(sv);
    x_cw = [positions(:, 1); velocities(:, 1)];
    x_cm = [positions(:, 2); velocities(:, 2)];

    a = coa.tether.springDamperAccel(t, x_cw, x_cm, eta, ...
                                     spring_damper.initial_length, ...
                                     length_dot, ...
                                     spring_damper.stiffness, ...
                                     spring_damper.damping, accel_fn);

    sv_dot = coa.util.joinState(velocities, reshape(a, 3, 2));
end

function exportFigures(figs, out_dir, names)
    % Save each figure as a vector PDF named names(k).pdf in out_dir.
    if ~isfolder(out_dir)
        mkdir(out_dir);
    end

    for k = 1:numel(figs)
        exportgraphics(figs(k), fullfile(out_dir, names(k) + ".pdf"), ...
                       'ContentType', 'vector');
    end
end
