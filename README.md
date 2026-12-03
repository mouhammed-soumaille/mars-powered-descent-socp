# mars-powered-descent-socp

Fuel-optimal Mars pinpoint landing via lossless convexification and second-order cone programming (SOCP):
a reproduction of Açıkmeşe & Ploen (2007), *Convex Programming Approach to Powered Descent Guidance for
Mars Landing*, J. Guidance, Control, and Dynamics 30(5).

EECE 648 project (American University of Beirut, Fall 2026): Mouhammed Soumaille, Omar Sinno, Fouad Hassanieh.

## What it does

The landing problem has a non-convex thrust annulus and a thrust/mass coupling. Following the paper, we
remove both with (1) a lossless slack relaxation, (2) the change of variables u = T/m, σ = Γ/m, z = ln m,
and (3) conservative Taylor bounds on e^(−z). The discretized problem (P4) is an SOCP solved with YALMIP
for a fixed flight time; a golden-section search over the flight time finds the fuel-optimal one.

## Results (N = 80)

| Case | Constraints beyond thrust bounds | t_f paper (s) | t_f ours (s) | Fuel paper (kg) | Fuel ours (kg) | Max gap \|σ − ‖u‖\| (m/s²) |
| --- | --- | --- | --- | --- | --- | --- |
| A | none | 72 | 72.21 | 387.9 | 388.23 | 2.7e-09 |
| B | no subsurface flight | 75 | 74.41 | 390.4 | 390.82 | 4.6e-09 |
| C | + 86° glide slope | 81 | 77.81 | 399.5 | 398.72 | 2.3e-09 |
| D | no subsurface flight, starts at rest | 69 | 70.00 | 293.6 | 293.44 | 9.5e-02 |
| E | + 90° thrust-pointing cone | 78 | 76.25 | 303.0 | 303.27 | 4.9e-09 |

Fuel matches the paper within 0.8 kg in all five cases. In Case D the relaxation is not tight at one switching
node. Case E uses the paper's two-pass pointing heuristic plus our own "polish" solve (`polish_slack` flag),
which is not from the paper and has no general guarantee. Full table with landing errors:
`validation/figures/validation_summary.csv`.

## Layout

```
solver/                  core solver (MATLAB + YALMIP)
  params.m               paper parameters and the paper's reported results
  solve_p4.m             solves the discretized SOCP (P4) for a fixed t_f
  tf_search.m            golden-section search on t_f, grid-search backup
  run_all_cases.m        runs Cases A–E, saves results and the comparison table
  plot_case.m            trajectory, thrust, throttle and pointing-angle plots
  results/               case_A.mat ... case_E.mat, comparison_table.mat
  figures/               case_X_paper.png and case_X_summary.png
validation/              checks on the solver output (Python)
  checks.py              relaxation gap, true thrust bounds, bang-bang, state
                         constraints, nonlinear simulation
  run_validation.py      runs the checks on solver/results, writes figures + CSV
  figures/               throttle_caseX.png, nonlinear_caseX.png, validation_summary.csv
sensitivity/
  sensitivity.m          sweeps glide-slope angle (Case C), minimum throttle and N (Case A)
slides/                  final presentation (PDF)
docs/                    project proposal
```

## Requirements

- MATLAB with [YALMIP](https://yalmip.github.io/) and an SOCP-capable solver (e.g. MOSEK, SeDuMi or SDPT3)
- Python 3 with the packages in `requirements.txt` (NumPy, SciPy, Matplotlib), for validation only

## How to run

**1. Solve all five cases (MATLAB),** from inside `solver/`:

```matlab
run_all_cases
```

This writes `case_X.mat`, the case figures and `comparison_table.mat` to `solver/results/`, and prints the
paper-vs-ours table. (The committed figures were moved to `solver/figures/`.)

**2. Validate (Python),** from the repository root:

```bash
pip install -r requirements.txt
python validation/run_validation.py            # defaults: solver/results -> validation/figures
```

**3. Sensitivity analysis (MATLAB),** from inside `sensitivity/` with the solver on the path:

```matlab
addpath('../solver')
sensitivity
```

Results go to `sensitivity/results/` (`glide_slope.csv`, `min_throttle.csv`, `node_sweep.csv` and plots).

## Solver interface

```matlab
p   = params();
sol = solve_p4(r0, v0, tf, N, flags, p);          % one SOCP for a fixed tf
[tf_opt, sol, hist] = tf_search(r0, v0, N, flags, p, tol);   % best tf
```

Positions are in metres with axis 1 pointing up, e.g. Case A: `r0 = [1500; 0; 2000]`, `v0 = [-75; 0; 100]`.

`flags` fields (defaults in `solve_p4.m`): `no_subsurface`, `glide_slope`, `theta_alt_max`,
`final_thrust_up`, `n_hat_f`, `pointing_constraint`, `v_cone`, `gamma_cone`, `polish_slack`, `scale`,
`solver`, `verbose`.

Main `sol` fields: `feasible`, `tf`, `N`, `dt`, `t`, `r`, `v`, `z`, `m`, `u`, `sigma`, `Tc`, `throttle`,
`theta_deg`, `fuel`, `obj`, `slack_gap`, `slack_gap_med`. Arrays have N + 1 columns; the control at the
last node is never applied.

## Known limitations

- Constraints are enforced only at the nodes.
- The final-thrust-up condition is placed on the last node's control, which is never applied; moving it to
  the previous node costs about 2.5–3 kg more fuel in Cases A–C.
- Case E: MATLAB occasionally reports a feasible t_f as infeasible, so its t_f* is less certain.
- The model ignores drag, wind, attitude dynamics and navigation uncertainty.

## AI use

AI assistance (Claude, by Anthropic) was used to prepare the presentation slides and speaker script, for the
Python cross-check, sensitivity and validation runs, and to write this README.

## Reference

B. Açıkmeşe, S. R. Ploen. Convex programming approach to powered descent guidance for Mars landing.
*J. Guidance, Control, and Dynamics* 30(5), 2007.
