# mars-powered-descent-socp

Fuel-optimal Mars pinpoint landing via lossless convexification and SOCP: a reproduction of
Açıkmeşe & Ploen (2007), *Convex Programming Approach to Powered Descent Guidance for Mars Landing*.

EECE 648 project: Mouhammed Soumaille, Omar Sinno, Fouad Hassanieh.

## Layout

```
solver/         Task 1: core solver (MATLAB + YALMIP)
validation/     Task 2: theory + validation checks (Python)
sensitivity/    Task 3: sensitivity analysis
solver/results/        caseA.mat ... caseE.mat saved by the solver
solver/figures/        plots
slides/         presentation
docs/           proposal
```

## Shared interface

```matlab
sol = solve_p4(r0, v0, tf, N, opts)
% sol fields: r, v, z, u, sigma, tf, fuel, status, solve_time
save('results/caseA.mat', '-struct', 'sol')
```
