# Chapter 6 — Cost of Fairness

This directory contains the MATLAB code and numerical results for Chapter 6 of the thesis. The analysis compares **totally blind (TB)** and **fastest-server-first (FSF)** routing in a heterogeneous many-server system under Halfin–Whitt scaling, focusing on congestion, safety staffing, and the value of information.

## Files

| Files | Purpose |
|---|---|
| `run_all.m` | Runs the numerical analyses and validation checks. |
| `run_final_analysis.m` | Produces the main cost-ratio, staffing, value-of-information, and finite-load results. |
| `run_sensitivity_analysis.m` | Examines congestion targets, heterogeneity, abandonment, and capacity uncertainty. |
| `run_formal_vpi_demo.m`, `run_information_demo.m` | Compare information settings and staffing decisions. |
| `run_baseline_demo.m`, `run_kappa_sensitivity.m` | Baseline policy comparisons and fairness-coefficient sensitivity. |
| `validate_stationary_moments.m`, `run_numerical_regression_tests.m` | Numerical consistency checks. |
| Other `.m` files | Stationary-moment calculations, quadrature, optimisation, and supporting functions. |
| `outputs/` | Saved PNG figures and CSV tables. |

## Reproducing the results

Open MATLAB in the `Chapter6` directory and run:

```matlab
output = run_all();
```

To reproduce only the principal Chapter 6 analyses, run:

```matlab
results = run_final_analysis();
```

The scripts write their figures and tables to `outputs/`. The saved outputs can be inspected without rerunning the calculations. The numerical routines use MATLAB and do not require the Statistics and Machine Learning Toolbox.

## Numerical framework

The calculations use the stationary moments of a piecewise Ornstein–Uhlenbeck diffusion. They consider target-based safety staffing, expected-cost optimisation, and sensitivity to service-rate heterogeneity and capacity uncertainty. Operational cost optimisation imposes nonnegative safety staffing (`beta_F >= 0`).

The **adaptive-staffing gap** in `run_information_demo.m` and the **formal value of perfect information** in `run_formal_vpi_demo.m` are distinct comparisons: the latter uses a common expected-cost objective under both information settings.

The numerical results illustrate the diffusion-based staffing model; they are not event-driven simulations of finite-server queueing systems.
