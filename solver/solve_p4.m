function sol = solve_p4(r0, v0, tf, N, flags, p)
% SOLVE_P4 Solve discretized Problem 4 (SOCP) via YALMIP for a fixed tf.

if nargin < 6 || isempty(p), p = params(); end
if nargin < 5 || isempty(flags), flags = struct(); end

flags = set_default_flags(flags, p);

% Physical validity check for log(m_wet - alpha * rho2 * tf)
if tf <= 0 || (p.m_wet - p.alpha * p.rho2 * tf <= 0)
    sol = infeasible_sol(tf);
    return;
end

% If thrust pointing constraint is active, use Section VI two-pass heuristic
if flags.pointing_constraint
    flags_pass1 = flags;
    flags_pass1.pointing_constraint = false;
    flags_pass1.polish_slack        = false;
    sol1 = solve_p4_single(r0, v0, tf, N, flags_pass1, p, []);
    if ~sol1.feasible
        sol = sol1;
        return;
    end
    sol = solve_p4_single(r0, v0, tf, N, flags, p, sol1.u);
else
    sol = solve_p4_single(r0, v0, tf, N, flags, p, []);
end
end

%% ------------------------------------------------------------------------
function sol = solve_p4_single(r0, v0, tf, N, flags, p, u_unc)
dt = tf / N;

% Scaling
if flags.scale
    Ls = 1000.0;      % m -> km
    Ts = 10.0;        % s -> 10 s
    Ms = p.m_wet;     % kg -> normalized by m_wet
else
    Ls = 1.0;
    Ts = 1.0;
    Ms = 1.0;
end

Vs = Ls / Ts;
As = Ls / (Ts^2);

r0_s    = r0(:) / Ls;
v0_s    = v0(:) / Vs;
g_s     = p.g(:) / As;
dt_s    = dt / Ts;
m_wet_s = p.m_wet / Ms;
alpha_s = p.alpha * Ls / Ts;
rho1_s  = p.rho1 / (Ms * As);
rho2_s  = p.rho2 / (Ms * As);

% Decision variables (N+1 nodes; intervals 1..N drive ZOH dynamics, node N+1 is at tf)
r_s     = sdpvar(3, N + 1, 'full');
v_s     = sdpvar(3, N + 1, 'full');
z_s     = sdpvar(1, N + 1, 'full');
u_s     = sdpvar(3, N + 1, 'full');
sigma_s = sdpvar(1, N + 1, 'full');

C = [];

% Boundary conditions (Eqs. 4-5)
C = [C, r_s(:, 1) == r0_s];
C = [C, v_s(:, 1) == v0_s];
C = [C, z_s(1)    == log(m_wet_s)];
C = [C, r_s(:, N + 1) == [0; 0; 0]];
C = [C, v_s(:, N + 1) == [0; 0; 0]];

% Discrete ZOH dynamics over intervals k = 1..N (Eqs. 26, 31)
for k = 1:N
    C = [C, r_s(:, k + 1) == r_s(:, k) + dt_s * v_s(:, k) + 0.5 * dt_s^2 * (u_s(:, k) + g_s)];
    C = [C, v_s(:, k + 1) == v_s(:, k) + dt_s * (u_s(:, k) + g_s)];
    C = [C, z_s(k + 1)    == z_s(k) - alpha_s * dt_s * sigma_s(k)];
end

% Control cone (Eq. 50) & Taylor thrust bounds (Eq. 51) at all nodes k = 1..N+1
for k = 1:(N + 1)
    C = [C, norm(u_s(:, k)) <= sigma_s(k)];

    t_k    = (k - 1) * dt_s;
    z0_k   = log(m_wet_s - alpha_s * rho2_s * t_k);
    mu1_k  = rho1_s * exp(-z0_k);
    mu2_k  = rho2_s * exp(-z0_k);
    dz     = z_s(k) - z0_k;
    s_norm = sigma_s(k) / mu1_k;

    % SOCP form of: mu1_k * (1 - dz + 0.5 * dz^2) <= sigma_s(k)
    C = [C, norm([2 * dz; 3 - dz - s_norm]) <= 1 + dz + s_norm];
    % Linear upper bound: sigma_s(k) <= mu2_k * (1 - dz)
    C = [C, sigma_s(k) <= mu2_k * (1 - dz)];
end

% Mass bounds (Eq. 52) at nodes k = 2..N+1
for k = 2:(N + 1)
    t_k = (k - 1) * dt_s;
    z_lb = log(m_wet_s - alpha_s * rho2_s * t_k);
    z_ub = log(m_wet_s - alpha_s * rho1_s * t_k);
    C = [C, z_lb <= z_s(k), z_s(k) <= z_ub];
end

% Optional: no subsurface flight (Eq. 7)
if flags.no_subsurface
    C = [C, r_s(1, :) >= 0];
end

% Optional: glide slope constraint (Eq. 11)
if flags.glide_slope
    tan_theta = tan(flags.theta_alt_max);
    for k = 1:N
        C = [C, norm(r_s(2:3, k)) <= tan_theta * r_s(1, k)];
    end
end

% Optional: final thrust pointing up at t = tf (Eq. 37)
if flags.final_thrust_up
    n_hat_f = flags.n_hat_f(:) / norm(flags.n_hat_f);
    C = [C, u_s(:, N + 1) == sigma_s(N + 1) * n_hat_f];
end

% Optional: thrust pointing constraint (Section VI heuristic, Eqs. 61-62)
if flags.pointing_constraint && ~isempty(u_unc)
    v_dir = flags.v_cone(:) / norm(flags.v_cone);
    gamma = flags.gamma_cone;
    for k = 1:(N + 1)
        uk_norm = norm(u_unc(:, k));
        r_hat = u_unc(:, k) / max(uk_norm, 1e-12);
        kappa1 = v_dir' * r_hat;
        kappa2 = norm(v_dir - kappa1 * r_hat);
        if kappa1 >= 0 || kappa2 >= gamma
            C = [C, v_dir' * u_s(:, k) >= gamma * sigma_s(k)];
        else
            C = [C, v_dir' * u_s(:, k) >= kappa2 * sigma_s(k)];
        end
    end
end

% Objective: minimize dt * sum(sigma(1:N)) (Eq. 47)
obj = dt_s * sum(sigma_s(1:N));

% Solve with primary solver + fallback if numerical trouble occurs
[diag, solver_used] = run_yalmip(C, obj, flags.solver, flags.verbose);

if ismember(diag.problem, [3, 4, 9])
    fallback = pick_fallback(solver_used);
    if ~isempty(fallback)
        [diag2, solver2] = run_yalmip(C, obj, fallback, flags.verbose);
        if diag2.problem == 0 || (diag.problem ~= 0 && diag2.problem == 3)
            diag = diag2;
            solver_used = solver2;
        end
    end
end

% Check feasibility
if diag.problem ~= 0 && diag.problem ~= 3 && diag.problem ~= 4
    sol = infeasible_sol(tf);
    sol.yalmip_problem = diag.problem;
    return;
end

r_val     = value(r_s);
v_val     = value(v_s);
z_val     = value(z_s);
u_val     = value(u_s);
sigma_val = value(sigma_s);

if any(isnan(sigma_val)) || any(isinf(sigma_val))
    sol = infeasible_sol(tf);
    sol.yalmip_problem = diag.problem;
    return;
end

if diag.problem == 4
    end_err = max([norm(r_val(:, end)) * Ls, norm(v_val(:, end)) * Vs]);
    if end_err > 1.0
        sol = infeasible_sol(tf);
        sol.yalmip_problem = diag.problem;
        return;
    end
end

% --- Slack-recovery polish when pointing constraint causes symmetric ||u|| < sigma ---
if flags.pointing_constraint && flags.polish_slack
    u_norm0 = sqrt(sum(u_val(:, 1:N).^2, 1));
    gap_vec = (sigma_val(1:N) - u_norm0) * As;
    gap_idx = find(gap_vec > 1e-3);

    if numel(gap_idx) >= 2
        k_start = gap_idx(1);
        k_end   = gap_idx(end);
        k_mid   = floor(k_start + 0.45 * (k_end - k_start));

        w_lat = zeros(1, N);
        w_lat(k_start:k_mid)     =  1.0;
        w_lat((k_mid + 1):k_end) = -1.0;

        % Weight < dt_s ensures sigma never inflates above rho1/m
        obj_val    = dt_s * sum(sigma_val(1:N));
        w_scale    = 0.3 * dt_s;
        obj_polish = obj - w_scale * sum(w_lat .* u_s(3, 1:N));
        C_polish   = [C, obj <= obj_val * (1 + 5e-3)];

        [diag_p, solver_p] = run_yalmip(C_polish, obj_polish, solver_used, flags.verbose);
        if ismember(diag_p.problem, [0, 3])
            sig_p = value(sigma_s);
            u_p   = value(u_s);
            if ~any(isnan(sig_p)) && ~any(isnan(u_p(:)))
                gap_p = max(abs(sig_p(1:N) - sqrt(sum(u_p(:, 1:N).^2, 1)))) * As;
                if gap_p < max(abs(gap_vec))
                    r_val       = value(r_s);
                    v_val       = value(v_s);
                    z_val       = value(z_s);
                    u_val       = u_p;
                    sigma_val   = sig_p;
                    diag        = diag_p;
                    solver_used = solver_p;
                end
            end
        end
    end
end

% Unscale outputs (all time series are length N+1 aligned with sol.t)
sol.feasible       = true;
sol.tf             = tf;
sol.N              = N;
sol.dt             = dt;
sol.t              = (0:N) * dt;
sol.t_u            = sol.t;
sol.r              = r_val * Ls;
sol.v              = v_val * Vs;
sol.z              = z_val + log(Ms);
sol.m              = exp(sol.z);
sol.u              = u_val * As;
sol.a              = sol.u + repmat(p.g(:), 1, N + 1);
sol.sigma          = sigma_val * As;
sol.Tc             = sol.u .* repmat(sol.m, 3, 1);
sol.Tc_norm        = sqrt(sum(sol.Tc.^2, 1));
sol.u_norm         = sqrt(sum(sol.u.^2, 1));
sol.throttle       = sol.Tc_norm / (p.n_thrusters * p.T_bar * cos(p.phi));
sol.slack_gap      = max(abs(sol.sigma(1:N) - sol.u_norm(1:N)));
sol.slack_gap_med  = median(abs(sol.sigma(1:N) - sol.u_norm(1:N)));
sol.theta_deg      = atan2d(sqrt(sol.Tc(2, :).^2 + sol.Tc(3, :).^2), sol.Tc(1, :));
sol.fuel           = p.m_wet - sol.m(end);
sol.obj            = dt * sum(sol.sigma(1:N));
if isempty(solver_used)
    sol.solver = 'default';
else
    sol.solver = solver_used;
end
sol.yalmip_problem = diag.problem;
end

%% ------------------------------------------------------------------------
function [diag, solver_used] = run_yalmip(C, obj, solver_name, verbose)
if isempty(solver_name) || strcmpi(solver_name, 'default')
    opts = sdpsettings('verbose', verbose);
    solver_used = '';
else
    opts = sdpsettings('solver', solver_name, 'verbose', verbose);
    solver_used = solver_name;
end
diag = optimize(C, obj, opts);
end

function fb = pick_fallback(current_solver)
if strcmpi(current_solver, 'sdpt3')
    fb = 'sedumi';
elseif strcmpi(current_solver, 'sedumi')
    fb = 'sdpt3';
else
    fb = 'sdpt3';
end
end

function sol = infeasible_sol(tf)
sol.feasible = false;
sol.tf       = tf;
sol.fuel     = Inf;
sol.obj      = Inf;
end

function flags = set_default_flags(flags, p)
if ~isfield(flags, 'no_subsurface'),       flags.no_subsurface = false; end
if ~isfield(flags, 'glide_slope'),         flags.glide_slope = false; end
if ~isfield(flags, 'theta_alt_max'),       flags.theta_alt_max = p.theta_alt_max; end
if ~isfield(flags, 'final_thrust_up'),     flags.final_thrust_up = false; end
if ~isfield(flags, 'n_hat_f'),             flags.n_hat_f = [1; 0; 0]; end
if ~isfield(flags, 'pointing_constraint'), flags.pointing_constraint = false; end
if ~isfield(flags, 'v_cone'),              flags.v_cone = [1; 0; 0]; end
if ~isfield(flags, 'gamma_cone'),          flags.gamma_cone = 0.0; end
if ~isfield(flags, 'polish_slack'),        flags.polish_slack = true; end
if ~isfield(flags, 'scale'),               flags.scale = true; end
if ~isfield(flags, 'solver'),              flags.solver = ''; end
if ~isfield(flags, 'verbose'),             flags.verbose = 0; end
end