function [fig_paper, fig_summary] = plot_case(sol, case_name, flags, p)
% PLOT_CASE Generate:
%   1) fig_paper:   6 paper plots (position, velocity, acceleration,
%                   net force, throttle level, theta)
%   2) fig_summary: 4 summary plots (position, 3D trajectory,
%                   thrust magnitude vs time, mass vs time)

if nargin < 4 || isempty(p), p = params(); end
if nargin < 3 || isempty(flags), flags = struct(); end

%% ========================================================================
%  FIGURE 1: All 6 Paper Plots (3x2 layout matching Figs. 5-7, 10-11)
%  ========================================================================
fig_paper = figure('Name', ['Case ' case_name ' - Paper Plots'], ...
                   'Position', [60, 60, 1050, 900]);

% 1) Position (m) vs Time
subplot(3, 2, 1);
plot(sol.t, sol.r(1, :), 'k-',  'LineWidth', 1.4); hold on;
plot(sol.t, sol.r(2, :), 'b--', 'LineWidth', 1.3);
plot(sol.t, sol.r(3, :), 'r-.', 'LineWidth', 1.4);
grid on;
ylabel('position, m');
legend('r_1', 'r_2', 'r_3', 'Location', 'best');

% 2) Velocity (m/s) vs Time
subplot(3, 2, 2);
plot(sol.t, sol.v(1, :), 'k-',  'LineWidth', 1.4); hold on;
plot(sol.t, sol.v(2, :), 'b--', 'LineWidth', 1.3);
plot(sol.t, sol.v(3, :), 'r-.', 'LineWidth', 1.4);
grid on;
ylabel('velocity, m/s');
legend('v_1', 'v_2', 'v_3', 'Location', 'best');

% 3) Acceleration (m/s^2) vs Time  (total acceleration: u + g)
subplot(3, 2, 3);
plot(sol.t_u, sol.a(1, :), 'k-',  'LineWidth', 1.4); hold on;
plot(sol.t_u, sol.a(2, :), 'b--', 'LineWidth', 1.3);
plot(sol.t_u, sol.a(3, :), 'r-.', 'LineWidth', 1.4);
grid on;
ylabel('acceleration, m/s^2');
legend('a_1', 'a_2', 'a_3', 'Location', 'best');

% 4) Net Force (kN) vs Time  (components Tc_1, Tc_2, Tc_3)
subplot(3, 2, 4);
plot(sol.t_u, sol.Tc(1, :) / 1e3, 'k-',  'LineWidth', 1.4); hold on;
plot(sol.t_u, sol.Tc(2, :) / 1e3, 'b--', 'LineWidth', 1.3);
plot(sol.t_u, sol.Tc(3, :) / 1e3, 'r-.', 'LineWidth', 1.4);
grid on;
ylabel('net force, kN');
legend('T_{c1}', 'T_{c2}', 'T_{c3}', 'Location', 'best');

% 5) Throttle Level vs Time
subplot(3, 2, 5);
plot(sol.t_u, sol.throttle, 'k.-', 'LineWidth', 1.3, 'MarkerSize', 8); hold on;
yline(p.T1 / p.T_bar, 'r--', 'LineWidth', 1.0);
yline(p.T2 / p.T_bar, 'r--', 'LineWidth', 1.0);
grid on;
xlabel('time, sec');
ylabel('throttle level');
ylim([0.25, 0.85]);

% 6) Theta (deg) vs Time
subplot(3, 2, 6);
plot(sol.t_u, sol.theta_deg, 'k.-', 'LineWidth', 1.3, 'MarkerSize', 8);
grid on;
xlabel('time, sec');
ylabel('\theta, deg');

if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
    sgtitle(sprintf('Case %s (Paper Plots): t_f^* = %.2f s, Fuel = %.2f kg', ...
                    case_name, sol.tf, sol.fuel));
end

%% ========================================================================
%  FIGURE 2: Existing 4 Summary Plots (Position, 3D, Thrust ||Tc||, Mass)
%  ========================================================================
fig_summary = figure('Name', ['Case ' case_name ' - Trajectory & Bounds'], ...
                     'Position', [140, 80, 1100, 800]);

% 1) Position vs Time
subplot(2, 2, 1);
plot(sol.t, sol.r(1, :), 'LineWidth', 1.6); hold on;
plot(sol.t, sol.r(2, :), '--', 'LineWidth', 1.4);
plot(sol.t, sol.r(3, :), ':', 'LineWidth', 1.6);
yline(0, 'k-', 'Alpha', 0.3);
grid on;
xlabel('Time [s]');
ylabel('Position [m]');
title(sprintf('Position vs Time (t_f^* = %.2f s)', sol.tf));
legend('r_1 (altitude)', 'r_2', 'r_3', 'Location', 'best');

% 2) 3D Trajectory (r2, r3, r1 so r1 is vertical altitude)
subplot(2, 2, 2);
plot3(sol.r(2, :), sol.r(3, :), sol.r(1, :), 'b-', 'LineWidth', 1.8); hold on;
plot3(sol.r(2, 1), sol.r(3, 1), sol.r(1, 1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
plot3(0, 0, 0, 'rp', 'MarkerSize', 11, 'MarkerFaceColor', 'r');
if isfield(flags, 'glide_slope') && flags.glide_slope
    h_max = max(sol.r(1, :)) * 1.05;
    rad_max = h_max * tan(p.theta_alt_max);
    [X, Y, Z] = cylinder([0, rad_max], 36);
    Z = Z * h_max;
    surf(X, Y, Z, 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'FaceColor', [0.8 0.3 0.3]);
end
grid on; axis equal;
xlabel('r_2 [m]');
ylabel('r_3 [m]');
zlabel('r_1 (altitude) [m]');
title('3D Landing Trajectory');
legend('Trajectory', 'Start', 'Target', 'Location', 'best');
view(35, 25);

% 3) Thrust Magnitude vs Time
subplot(2, 2, 3);
plot(sol.t_u, sol.Tc_norm / 1e3, 'b-', 'LineWidth', 1.6); hold on;
yline(p.rho1 / 1e3, 'r--', 'LineWidth', 1.1);
yline(p.rho2 / 1e3, 'r--', 'LineWidth', 1.1);
grid on;
xlabel('Time [s]');
ylabel('Net Thrust ||T_c|| [kN]');
title(sprintf('Net Thrust vs Time (max slack gap = %.2e)', sol.slack_gap));
legend('||T_c(t)||', '\rho_1 / \rho_2 bounds', 'Location', 'best');
ylim([0, 1.15 * p.rho2 / 1e3]);

% 4) Mass vs Time
subplot(2, 2, 4);
plot(sol.t, sol.m, 'b-', 'LineWidth', 1.6); hold on;
yline(p.m_wet, 'k--', 'LineWidth', 1.0);
yline(p.m_dry, 'r--', 'LineWidth', 1.1);
grid on;
xlabel('Time [s]');
ylabel('Mass [kg]');
title(sprintf('Mass vs Time (Fuel = %.2f kg)', sol.fuel));
legend('m(t)', 'm_{wet}', 'm_{dry}', 'Location', 'best');
ylim([p.m_dry - 50, p.m_wet + 50]);

if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
    sgtitle(sprintf('Case %s (Summary): t_f^* = %.2f s, Fuel = %.2f kg', ...
                    case_name, sol.tf, sol.fuel));
end
end