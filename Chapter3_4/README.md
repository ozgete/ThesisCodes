# Chapters 3–4: Heterogeneous JSQ simulations

This folder contains MATLAB code and saved numerical results for Chapters 3 and 4 of the thesis, covering transient and stationary analyses of join-the-shortest-queue (JSQ) systems with heterogeneous server service rates in the Halfin–Whitt regime.

## Files

| File | Description |
| --- | --- |
| `jsq_des_crn_iid_screened_with_tails.m` | Main discrete-event simulation comparing five JSQ routing policies using common random numbers. |
| `jsq_des_crn_iid_screened_results.mat` | Saved simulation results used to reproduce the figures without rerunning the simulation. |
| `redraw_profiles_original_style.m` | Chapter 3 fairness (`eta`) and occupancy (`xi_2`) profiles. |
| `plot_thesis_jfsq_rr.m` | Chapter 4 JFSQ–RR comparison, including the two-part thesis figure. |
| `plot_saved_jsq_outputs.m` | Ten additional diagnostic figures and a summary CSV. |

## Reproducing the figures

Place the files in the same directory, set it as MATLAB's current folder, and run:

```matlab
% Chapter 3 figures
redraw_profiles_original_style('jsq_des_crn_iid_screened_results.mat');

% Chapter 4 figures
plot_thesis_jfsq_rr('jsq_des_crn_iid_screened_results.mat');

% Additional figures and summary statistics
plot_saved_jsq_outputs('jsq_des_crn_iid_screened_results.mat');
```

These commands use the saved `.mat` file and **do not rerun the simulation**. The Chapter 3 figures are saved in the current folder; the other plotting scripts save their outputs in `figures_from_saved_mat/` by default.

## Simulation settings

The model has `n = 500` parallel FCFS servers with heterogeneous exponential service rates. Poisson arrivals have total rate \(n\lambda^n = n-\beta\sqrt n\). The experiment compares **JFSQ, JFIQ, RR, LISF and SSF** using 50 replications, service rates initially sampled from `Uniform[0.7, 1.3]`, `T_end = 3000`, `T_burn = 300`, and nominal \(\beta\) values `[0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3]`. Here **RR means random shortest-queue tie-breaking**, not round-robin routing.

Service-rate samples are screened to ensure positive aggregate capacity slack at the smallest simulated \(\beta\). Consequently, accepted service-rate vectors follow a *conditional* distribution rather than an unconditional iid uniform law.

## Numerical results and interpretation

The simulation records event-integrated time averages, snapshot averages, paired policy differences, and measure-valued profiles. The term *exact time average* refers to integration along a simulated trajectory, **not** to an exact stationary expectation. The Chapter 3 `eta` profile records the distribution of cumulative idle time over the post-burn-in window, while `xi_2` is a time-averaged occupancy measure.

The original diagnostic plots use nominal \(\beta\). The Chapter 4 thesis figure instead uses the **replication-averaged realised effective slack**

\[
\overline{\beta}_{\mathrm{eff}}^n
=\frac{1}{R}\sum_{r=1}^{R}\left[\beta+\sqrt n\left(\overline\mu^{n,r}-1\right)\right],
\]

labelled \(\varsigma+\nu\) in the thesis figure. Its vertical values are the signed JFSQ–RR paired differences with approximate 95% confidence intervals.

These finite-horizon experiments illustrate the theoretical results but do not prove stationary convergence or optimality. Near-critical replications at small \(\beta\) may require longer burn-in periods.

## Running the full simulation (optional)

```matlab
jsq_des_crn_iid_screened_with_tails
```

This run is computationally intensive and overwrites the saved `.mat` results if executed in the same directory.
