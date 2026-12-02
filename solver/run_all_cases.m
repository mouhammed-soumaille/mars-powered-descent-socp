clear; clc; close all;
p = params();

if ~exist('results', 'dir')
    mkdir('results');
end

N = 80;

cases = struct([]);

% Case A: No subsurface constraint (Fig. 5)
cases(1).name  = 'A';
cases(1).r0    = [1500; 0; 2000];
cases(1).v0    = [-75; 0; 100];
cases(1).flags = struct('no_subsurface', false, 'glide_slope', false, ...
                        'final_thrust_up', true, 'pointing_constraint', false);

% Case B: With no-subsurface constraint (Fig. 6)
cases(2).name  = 'B';
cases(2).r0    = [1500; 0; 2000];
cases(2).v0    = [-75; 0; 100];
cases(2).flags = struct('no_subsurface', true, 'glide_slope', false, ...
                        'final_thrust_up', true, 'pointing_constraint', false);

% Case C: With 86 deg glide slope constraint (Figs. 7-8)
cases(3).name  = 'C';
cases(3).r0    = [1500; 0; 2000];
cases(3).v0    = [-75; 0; 100];
cases(3).flags = struct('no_subsurface', true, 'glide_slope', true, ...
                        'final_thrust_up', true, 'pointing_constraint', false);

% Case D: Vertical descent without thrust pointing constraint (Fig. 10)
cases(4).name  = 'D';
cases(4).r0    = [5000; 0; 0];
cases(4).v0    = [0; 0; 0];
cases(4).flags = struct('no_subsurface', true, 'glide_slope', false, ...
                        'final_thrust_up', true, 'pointing_constraint', false);

% Case E: Vertical descent with 90 deg thrust pointing constraint (Fig. 11)
cases(5).name  = 'E';
cases(5).r0    = [5000; 0; 0];
cases(5).v0    = [0; 0; 0];
cases(5).flags = struct('no_subsurface', true, 'glide_slope', false, ...
                        'final_thrust_up', true, 'pointing_constraint', true, ...
                        'v_cone', [1; 0; 0], 'gamma_cone', cos(deg2rad(90)));

n_cases          = numel(cases);
CaseNames        = cell(n_cases, 1);
Paper_tf         = zeros(n_cases, 1);
Our_tf           = zeros(n_cases, 1);
Paper_Fuel       = zeros(n_cases, 1);
Our_Fuel         = zeros(n_cases, 1);
Fuel_Diff        = zeros(n_cases, 1);
Max_Slack_Gap    = zeros(n_cases, 1);
Median_Slack_Gap = zeros(n_cases, 1);

for i = 1:n_cases
    c = cases(i);
    c.flags.scale  = true;
    c.flags.solver = '';

    fprintf('=== Solving Case %s ===\n', c.name);
    [tf_opt, sol, hist] = tf_search(c.r0, c.v0, N, c.flags, p, 0.05);

    % Save .mat
    save(fullfile('results', ['case_' c.name '.mat']), 'sol', 'tf_opt', 'hist', 'c', 'p');

    % Plot & save both figures
    [fig_paper, fig_summary] = plot_case(sol, c.name, c.flags, p);
    saveas(fig_paper,   fullfile('results', ['case_' c.name '_paper.png']));
    saveas(fig_summary, fullfile('results', ['case_' c.name '_summary.png']));

    % Record metrics
    paper_vals          = p.PAPER.(c.name);
    CaseNames{i}        = c.name;
    Paper_tf(i)         = paper_vals(1);
    Our_tf(i)           = tf_opt;
    Paper_Fuel(i)       = paper_vals(2);
    Our_Fuel(i)         = sol.fuel;
    Fuel_Diff(i)        = sol.fuel - paper_vals(2);
    Max_Slack_Gap(i)    = sol.slack_gap;
    Median_Slack_Gap(i) = sol.slack_gap_med;
end

T = table(CaseNames, Paper_tf, Our_tf, Paper_Fuel, Our_Fuel, Fuel_Diff, Max_Slack_Gap, Median_Slack_Gap);
disp(' ');
disp('================ Paper vs Our Results ================');
disp(T);
save(fullfile('results', 'comparison_table.mat'), 'T');