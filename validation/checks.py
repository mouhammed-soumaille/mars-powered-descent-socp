import numpy as np
from scipy.io import loadmat
from scipy.integrate import solve_ivp

import params as P


# ---------------- Loading ----------------

def _as_3xn(a):
    # make sure vectors are stored as 3 x n
    a = np.atleast_2d(np.asarray(a, dtype=float))
    return a if a.shape[0] == 3 else a.T

def load_solution(path):
    # read a .mat file saved by solver/run_all_cases.m
    # the file holds a struct called "sol"; u and sigma have N+1 columns,
    # the last one is the node at tf, which no time step uses
    d = loadmat(path, squeeze_me=True, struct_as_record=False)
    s = d["sol"]
    N = int(s.N)
    sol = {
        "r": _as_3xn(s.r),
        "v": _as_3xn(s.v),
        "z": np.ravel(s.z).astype(float),
        "u": _as_3xn(s.u)[:, :N],
        "sigma": np.ravel(s.sigma).astype(float)[:N],
        "tf": float(s.tf),
        "status": "feasible" if s.feasible else "infeasible",
    }
    sol["N"] = N
    sol["dt"] = sol["tf"] / N
    return sol


def time_grid(sol):
    return np.arange(sol["N"] + 1) * sol["dt"]


def taylor_bounds(sol):
    # lower and upper bounds on sigma from eq. (7)
    t = time_grid(sol)[:-1]
    z = sol["z"][:-1]
    z0 = np.log(P.m_wet - P.alpha * P.rho2 * t)
    mu1 = P.rho1 * np.exp(-z0)
    mu2 = P.rho2 * np.exp(-z0)
    dz = z - z0
    lower = mu1 * (1 - dz + 0.5 * dz**2)
    upper = mu2 * (1 - dz)
    return lower, upper


# ---------------- Check 1: relaxation gap ----------------

def relaxation_gap(sol, tol=1e-3):
    # Lemma 1 says sigma = ||u||. Returns the max gap, the max relative gap,
    # and the steps where the relative gap is above tol.
    norm_u = np.linalg.norm(sol["u"], axis=0)
    gap = sol["sigma"] - norm_u
    rel = gap / np.maximum(sol["sigma"], 1e-12)
    bad = np.where(rel > tol)[0]
    return float(np.max(gap)), float(np.max(rel)), bad.tolist()


# ---------------- Check 2: real thrust bounds ----------------

def recover_thrust(sol):
    # real thrust T = m*u, at the start and end of each step
    m = np.exp(sol["z"])
    norm_u = np.linalg.norm(sol["u"], axis=0)
    thrust_start = m[:-1] * norm_u
    thrust_end = m[1:] * norm_u
    gamma = m[:-1] * sol["sigma"]
    return {"m": m, "T_start": thrust_start, "T_end": thrust_end, "Gamma": gamma}


def check_true_bounds(sol, tol=1e-3):
    # Check rho1 <= ||T|| <= rho2.
    # At the nodes it should hold exactly. At the end of a step it can dip a
    # little below rho1, because the mass drops while u stays the same.
    th = recover_thrust(sol)

    def worst(T):
        # relative violation below rho1 and above rho2
        below = max(0.0, (P.rho1 - T.min()) / P.rho1)
        above = max(0.0, (T.max() - P.rho2) / P.rho2)
        return below, above

    node_below, node_above = worst(th["T_start"])
    end_below, end_above = worst(th["T_end"])
    return {
        "min_thrust": float(min(th["T_start"].min(), th["T_end"].min())),
        "max_thrust": float(max(th["T_start"].max(), th["T_end"].max())),
        "node_below": node_below, "node_above": node_above,
        "end_below": end_below, "end_above": end_above,
        "ok_at_nodes": bool(node_below <= tol and node_above <= tol),
    }


# ---------------- Check 3: bang-bang ----------------

def check_bang_bang(sol, tol=0.01):
    # Is sigma at its upper bound, lower bound, or in between?
    # level = 0 at the lower bound, 1 at the upper bound.
    lower, upper = taylor_bounds(sol)
    level = (sol["sigma"] - lower) / (upper - lower)
    at_max = level > 1 - tol
    at_min = level < tol
    between = ~(at_max | at_min)

    # count the switches between max and min
    labels = np.where(at_max, 1, np.where(at_min, -1, 0))
    switches = int(np.sum(labels[1:] != labels[:-1]))
    return {
        "level": level,
        "frac_max": float(at_max.mean()),
        "frac_min": float(at_min.mean()),
        "frac_between": float(between.mean()),
        "n_between": int(between.sum()),
        "n_switches": switches,
    }


# ---------------- Check 4: state constraints ----------------

def check_state_constraints(sol, glide_slope_deg=None):
    # lowest altitude, and the glide-slope margin (>= 0 means satisfied)
    r = sol["r"]
    out = {"min_altitude": float(r[0].min())}
    if glide_slope_deg is not None:
        slack = r[0] * np.tan(np.deg2rad(glide_slope_deg)) - np.linalg.norm(r[1:], axis=0)
        out["min_glide_slack"] = float(slack.min())
    return out


# ---------------- Check 5: nonlinear simulation ----------------

def simulate_nonlinear(sol, r0, v0):
    # Fly the real dynamics r'' = g + T/m, m' = -alpha ||T|| with the computed
    # thrust, held constant on each step, and see where the lander ends up.
    N, dt = sol["N"], sol["dt"]
    m_nodes = np.exp(sol["z"])
    m_mid = 0.5 * (m_nodes[:-1] + m_nodes[1:])
    T = sol["u"] * m_mid                  # thrust force on each step

    def rhs(t, x):
        k = min(int(t / dt), N - 1)
        r, v, m = x[0:3], x[3:6], x[6]
        a = P.g + T[:, k] / m
        mdot = -P.alpha * np.linalg.norm(T[:, k])
        return np.concatenate([v, a, [mdot]])

    x = np.concatenate([r0, v0, [P.m_wet]])
    traj = [x.copy()]
    for k in range(N):  # one step at a time, since the thrust jumps at the nodes
        res = solve_ivp(rhs, (k * dt, (k + 1) * dt), x, rtol=1e-10, atol=1e-8,
                        t_eval=[(k + 1) * dt])
        x = res.y[:, -1]
        traj.append(x.copy())
    traj = np.array(traj).T

    socp_final_mass = m_nodes[-1]
    return {
        "traj": traj,
        "final_pos_error": float(np.linalg.norm(traj[0:3, -1])),
        "final_vel_error": float(np.linalg.norm(traj[3:6, -1])),
        "max_pos_deviation": float(np.max(np.linalg.norm(traj[0:3] - sol["r"], axis=0))),
        "sim_fuel": float(P.m_wet - traj[6, -1]),
        "socp_fuel": float(P.m_wet - socp_final_mass),
    }


# ---------------- Run all checks on one case ----------------

def validate(sol, r0, v0, glide_slope_deg=None):
    gap_abs, gap_rel, gap_nodes = relaxation_gap(sol)
    bounds = check_true_bounds(sol)
    bb = check_bang_bang(sol)
    states = check_state_constraints(sol, glide_slope_deg)
    sim = simulate_nonlinear(sol, np.asarray(r0, float), np.asarray(v0, float))
    return {
        "tf": sol["tf"],
        "fuel": float(P.m_wet - np.exp(sol["z"][-1])),
        "gap_abs": gap_abs,
        "gap_rel": gap_rel,
        "gap_nodes": gap_nodes,
        "bounds_ok_at_nodes": bounds["ok_at_nodes"],
        "worst_below_rho1_in_interval": bounds["end_below"],
        "min_thrust": bounds["min_thrust"],
        "max_thrust": bounds["max_thrust"],
        "frac_max": bb["frac_max"],
        "frac_min": bb["frac_min"],
        "frac_between": bb["frac_between"],
        "n_switches": bb["n_switches"],
        "min_altitude": states["min_altitude"],
        "min_glide_slack": states.get("min_glide_slack", np.nan),
        "landing_pos_err": sim["final_pos_error"],
        "landing_vel_err": sim["final_vel_error"],
        "max_pos_dev": sim["max_pos_deviation"],
        "sim_fuel": sim["sim_fuel"],
        "_sim": sim,
        "_bb": bb,
    }