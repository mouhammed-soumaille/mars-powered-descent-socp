function [best_tf, best_sol, hist] = tf_search(r0, v0, N, flags, p, tol)
% TF_SEARCH Find minimum-fuel time of flight tf in [t_min, t_max].
% Uses golden-section search (infeasible -> Inf), with grid search backup.

if nargin < 6 || isempty(tol), tol = 0.05; end
if nargin < 5 || isempty(p), p = params(); end

% Physical bounds on tf (Eq. 55)
t_min = p.m_dry * norm(v0) / p.rho2;
t_min = max(t_min, 5.0); % guard against v0 = 0 giving t_min = 0
t_max = p.m_fuel / (p.alpha * p.rho1);

% Memoization across evaluations
eval_tfs  = [];
eval_fuel = [];
best_fuel = Inf;
best_tf   = NaN;
best_sol  = [];

    function f = eval_tf(tf_val)
        % Return cached value if already evaluated within 1e-6 s
        if ~isempty(eval_tfs)
            [d, idx] = min(abs(eval_tfs - tf_val));
            if d < 1e-6
                f = eval_fuel(idx);
                return;
            end
        end
        s = solve_p4(r0, v0, tf_val, N, flags, p);
        if s.feasible
            f = s.fuel;
        else
            f = Inf;
        end
        eval_tfs(end + 1)  = tf_val;
        eval_fuel(end + 1) = f;
        if f < best_fuel
            best_fuel = f;
            best_tf   = tf_val;
            best_sol  = s;
        end
    end

% --- Primary: Golden-section search on [t_min, t_max] ---
[gs_ok] = run_golden_section(t_min, t_max, tol, @eval_tf);

% --- Backup: Grid search if golden-section hit double-Inf or found nothing ---
if ~gs_ok || isinf(best_fuel)
    fprintf('  [tf_search] Triggering grid-search backup over [%.1f, %.1f] s...\n', t_min, t_max);
    n_grid = 31;
    t_grid = linspace(t_min, t_max, n_grid);
    f_grid = zeros(size(t_grid));
    for i = 1:n_grid
        f_grid(i) = eval_tf(t_grid(i));
    end
    [min_f, idx] = min(f_grid);
    if ~isinf(min_f)
        a_b = t_grid(max(1, idx - 1));
        b_b = t_grid(min(n_grid, idx + 1));
        run_golden_section(a_b, b_b, tol, @eval_tf);
    end
end

hist.tf   = eval_tfs;
hist.fuel = eval_fuel;
end

%% ------------------------------------------------------------------------
function ok = run_golden_section(a, b, tol, eval_fn)
phi = (sqrt(5) - 1) / 2;
x1 = b - phi * (b - a);
x2 = a + phi * (b - a);
f1 = eval_fn(x1);
f2 = eval_fn(x2);

ok = true;
while (b - a) > tol
    if isinf(f1) && isinf(f2)
        ok = false;
        return;
    elseif f1 < f2
        b  = x2;
        x2 = x1;
        f2 = f1;
        x1 = b - phi * (b - a);
        f1 = eval_fn(x1);
    else
        a  = x1;
        x1 = x2;
        f1 = f2;
        x2 = a + phi * (b - a);
        f2 = eval_fn(x2);
    end
end
end