# MATLAB package: figures and table of the paper

This package generates the numerical studies reported in the manuscript from initial conditions. No stored trajectory is
read as an input. Figures are drawn from the results in memory.

## Run

```matlab
cd matlab
reproduce_paper          % or, from a shell: matlab -batch reproduce_paper
```

It takes about four minutes with MATLAB R2024b and writes into `figures/`:

| output | in the manuscript |
|---|---|
| `fig_boundary.pdf` | Fig. 1, chart-domain obstruction (the only ambient auxiliary-system experiment) |
| `fig_radial_performance.pdf` | Fig. 2, radial chart comparison |
| `fig_boundary_effort.pdf` | Fig. 3, fixed-axis boundary study |
| `fig_so4.pdf` | Fig. 4, fixed-time stabilization on SO(4) |
| `fig_benchmarks.pdf` | Fig. 5, comparison with Zou et al. and Guan et al. |
| `direct_benchmarks.csv` | Table 1 (rows with `protocol = matched`) |
| `fig_settling.pdf`, `fig_so3.pdf`, other CSV files | supplementary studies and trajectories |

## What is integrated

| study | method |
|---|---|
| chart-domain obstruction | ambient double integrator, deliberately not a physical trajectory |
| settling-time and radial-chart studies | fixed-axis physical rigid body, stiff solver on the exponential angle (`ode15s`, 1e-9/1e-11) |
| boundary effort | the physical feedback at given initial states, and the fixed-axis plant with sampled pre-entry peaks |
| SO(3) and SO(4) studies | reduced rotational dynamics with adaptive Runge-Kutta-Munthe-Kaas integration (1e-7/1e-9, maximum step 0.01 s) |
| benchmark | Euler's equations of a rigid body, inertia diag(0.8, 1.1, 1.4) kg m^2, with the actual torque laws |

The input is recomputed at every integrator stage. No projection of R, clipping, smoothing, reset or saturation is used.
A numerical failure or a chart-domain exit is reported as such, never replaced by a successful result.

Reported times are first entries into an error ball (1e-4, 1e-6 for the radial study, 1e-3 for the benchmark), not
dwell-based settling times. Peaks are sampled. Integrals are over the integrated interval. The 179 degree boundary
trials and the matched benchmark trials are repeated at tighter tolerances as a sensitivity check.

## Files

* `reproduce_paper.m`: entry point.
* `run_all_studies.m`: parameters, initial conditions and the studies.
* `simulate_fixed_axis.m`, `fixed_axis_feedback.m`: one-axis plant and feedback.
* `simulate_lie_plant.m`: SO(n) Lie-group integrator.
* `polynomial_chart_feedback.m`, `auxiliary_law.m`: chart feedback and the auxiliary laws.
* `run_lie_studies.m`, `attitude_torque.m`: benchmark and the standalone torque laws (proposed, Zou et al., Guan et al.).
* `skew_basis.m`, `hat_basis.m`, `vee_basis.m`: geometry utilities.
* `make_manuscript_figures.m`, `plot_radial_studies.m`: plotting.
* `check_scalar.py`: an independent fixed-axis spot check in Python (optional, not called by MATLAB).

## Verification

The package was run end to end with MATLAB R2024b. The regenerated figures match the manuscript, and
`direct_benchmarks.csv` reproduces Table 1 to every printed digit. The physics-engine port in `../physics` evaluates
these same functions to within 1.3e-14 relative error, and the Drake simulations reproduce the benchmark and the SO(4)
traces (see `../physics/results/SUMMARY.md`).
