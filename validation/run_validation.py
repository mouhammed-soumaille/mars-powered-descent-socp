import os
import sys
import csv

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import params as P
import checks as C

GLIDE_SLOPE = {"C": 86.0}   # only Case C has a glide slope


def plot_throttle(sol, res, name, outdir):
    # thrust magnitude over time, with the bounds rho1 and rho2
    t = C.time_grid(sol)[:-1]
    th = C.recover_thrust(sol)

    plt.figure(figsize=(7, 3.5))
    plt.step(t, th["T_start"] / 1e3, where="post", lw=2, label="||T_c|| = m ||u||")
    plt.step(t, th["Gamma"] / 1e3, where="post", ls="--", label="Gamma = m sigma")
    plt.axhline(P.rho1 / 1e3, color="k", ls=":", label="rho1, rho2")
    plt.axhline(P.rho2 / 1e3, color="k", ls=":")
    plt.xlabel("time [s]")
    plt.ylabel("thrust [kN]")
    plt.title(f"Case {name}: throttle (gap = {res['gap_abs']:.1e})")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, f"throttle_case{name}.png"), dpi=150)
    plt.close()


def plot_nonlinear(sol, res, name, outdir):
    # SOCP trajectory vs the nonlinear simulation
    t = C.time_grid(sol)
    traj = res["_sim"]["traj"]
    panels = [("altitude [m]", sol["r"][0], traj[0]),
              ("crossrange [m]", sol["r"][2], traj[2]),
              ("mass [kg]", np.exp(sol["z"]), traj[6])]

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
    for ax, (title, socp, sim) in zip(axes, panels):
        ax.plot(t, socp, lw=2, label="SOCP")
        ax.plot(t, sim, "--", label="nonlinear sim")
        ax.set_title(title)
        ax.set_xlabel("time [s]")
    axes[0].legend(fontsize=8)
    fig.suptitle(f"Case {name}: landing error {res['landing_pos_err']:.2f} m")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"nonlinear_case{name}.png"), dpi=150)
    plt.close(fig)


def main(results_dir="solver/results", fig_dir="validation/figures"):
    os.makedirs(fig_dir, exist_ok=True)
    rows = []

    for name in "ABCDE":
        path = os.path.join(results_dir, f"case_{name}.mat")
        if not os.path.exists(path):
            print(f"skipping case {name}: {path} not found")
            continue

        sol = C.load_solution(path)
        res = C.validate(sol, sol["r"][:, 0], sol["v"][:, 0], GLIDE_SLOPE.get(name))
        plot_throttle(sol, res, name, fig_dir)
        plot_nonlinear(sol, res, name, fig_dir)

        paper_tf, paper_fuel = P.PAPER[name]
        rows.append({
            "case": name,
            "tf": round(res["tf"], 2),
            "paper_tf": paper_tf,
            "fuel": round(res["fuel"], 2),
            "paper_fuel": paper_fuel,
            "gap": f"{res['gap_abs']:.1e}",
            "lossy_steps": len(res["gap_nodes"]),
            "bounds_ok": res["bounds_ok_at_nodes"],
            "pct_between_bounds": round(100 * res["frac_between"]),
            "landing_error_m": round(res["landing_pos_err"], 3),
            "landing_vel_error": round(res["landing_vel_err"], 4),
        })

    if not rows:
        print("No results found.")
        return

    # save the table as a CSV file
    with open(os.path.join(fig_dir, "validation_summary.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    # print the table
    print(" | ".join(rows[0].keys()))
    for row in rows:
        print(" | ".join(str(v) for v in row.values()))


if __name__ == "__main__":
    main(*sys.argv[1:3])